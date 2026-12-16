"""
Combines the two behaviours of
- GeneratePanelData: use HPO terms attached to participants to match panels to families
- QueryPanelApp: Use the PanelApp API to get all genes and panels relevant to the analysis

Takes as input:
- The downloaded PanelApp data
- Optionally a Pedigree file which can contain HPO terms, these would be used to match panels to families
"""

from argparse import ArgumentParser
from collections import defaultdict
from string import punctuation

import networkx as nx
import pendulum
from loguru import logger
from mendelbrot.pedigree_parser import PedigreeParser
from networkx.exception import NetworkXError
from obonet import read_obo

from talos.config import config_retrieve
from talos.models import (
    DownloadedPanelApp,
    DownloadedPanelAppGene,
    DownloadedPanelAppRegion,
    DownloadedPanelAppStr,
    GeneDetail,
    HpoTerm,
    PanelApp,
    PanelShort,
    ParticipantHPOPanels,
    RegionDetail,
    StrDetail,
)
from talos.utils import GREEN_CONFIDENCE, read_json_from_path

PANELAPP_BASE_PANEL = 137
X_CHROMOSOME = {'X'}
# most lenient to most conservative. Usage = if we have two MOIs for the same gene, take the broadest
ORDERED_MOIS = [
    'Mono_And_Biallelic',
    'Monoallelic',
    'Hemi_Mono_In_Female',
    'Hemi_Bi_In_Female',
    'Biallelic',
    'Mitochondrial',
]
IRRELEVANT_MOI = {'unknown', 'other'}

# we consider a gene new, and worth flagging, if it was made Green in a panel within this time frame
WITHIN_X_MONTHS = 6

MIN_GENE_CONFIDENCE: int = 3

try:
    DEFAULT_PANEL = config_retrieve(['GeneratePanelData', 'default_panel'], PANELAPP_BASE_PANEL)
    WITHIN_X_MONTHS = config_retrieve(['GeneratePanelData', 'within_x_months'], WITHIN_X_MONTHS)
    MIN_GENE_CONFIDENCE = config_retrieve(['GeneratePanelData', 'confidence_level'], MIN_GENE_CONFIDENCE)
except KeyError:
    logger.warning('Config environment variable TALOS_CONFIG not set, falling back to Aussie PanelApp')
    DEFAULT_PANEL = PANELAPP_BASE_PANEL

# create a datetime threshold
NEW_THRESHOLD = pendulum.now().subtract(months=WITHIN_X_MONTHS)

# expired data check - raise errors when the downloaded PanelApp data is 2+ months old, request a refresh
EXPIRED_DOWNLOAD = pendulum.now().subtract(months=2)
MOI_FOR_CUSTOM_GENES = 'Mono_And_Biallelic'
CUSTOM_PANEL_ID = 0
# genes on the custom panel are always treated as Green
CUSTOM_PANEL_CONFIDENCE = 3


def cli_main():
    logger.info('Starting HPO~Panel matching')
    parser = ArgumentParser()
    parser.add_argument('--input', help='Pre-Downloaded PanelApp data', required=True)
    parser.add_argument('--output', help='Path to write JSON output to', required=True)
    parser.add_argument('--pedigree', help='Pedigree file, optionally including HPO terms', required=True)
    parser.add_argument('--hpo', help='Localised copy of HPO obo file', required=False)
    args = parser.parse_args()
    main(panel_data=args.input, output_file=args.output, pedigree_path=args.pedigree, hpo_file=args.hpo)


def extract_participant_data_from_pedigree(
    pedigree: PedigreeParser,
    hpo_lookup: dict[str, str],
) -> tuple[PanelApp, set[str]]:
    """
    read the extended pedigree file, pull out family details and HPO terms

    Args:
        pedigree (str): PedigreeParser object, optionally including HPO terms
        hpo_lookup (dict): lookup of all HPO terms in the currently loaded ontology

    Returns:
        a PanelApp shell, and a set of all HPO terms
    """

    # generate an empty result holder
    shell = PanelApp()

    all_hpos: set[str] = set()

    for participant in pedigree.participants.values():
        shell.participants[participant.sample_id] = ParticipantHPOPanels(
            family_id=participant.family_id,
            hpo_terms=[
                HpoTerm(id=hpo_term, label=hpo_lookup.get(hpo_term, hpo_term)) for hpo_term in participant.hpo_terms
            ],
            panels={DEFAULT_PANEL},
        )
        all_hpos.update(participant.hpo_terms)

    return shell, all_hpos


def match_hpos_to_panels(
    hpo_panel_map: dict[int, list[HpoTerm]],
    all_hpos: set[str],
    hpo_graph: nx.MultiDiGraph | None = None,
) -> dict[str, set[int]]:
    """
    take the HPO terms from the participant metadata, and match to panels

    Args:
        hpo_panel_map (dict): dict of panel IDs to hpo details
        hpo_graph (networkx.MultiDiGraph): an opened HPO graph, or None if absent
        all_hpos (set[str]): collection of all unique HPO terms

    Returns:
        a dictionary linking all HPO terms to a corresponding set of Panel IDs
    """

    # create a fresh object to hold all matched hpos to panels
    hpo_to_panels: dict[str, set[int]] = defaultdict(set)

    if hpo_graph is None:
        return dict(hpo_to_panels)

    # re-index the HPO terms to the panel IDs
    panel_per_hpo = defaultdict(set)
    for panel_id, hpo_terms in hpo_panel_map.items():
        for phenopacket_hpo in hpo_terms:
            panel_per_hpo[phenopacket_hpo.id].add(panel_id)

    # cycle through all HPO terms in the cohort
    # for each term chase it back to the HPO ontology root
    # if there are any hits between the HPO chain and a panel HPO, retain that connection
    for hpo_string in all_hpos:
        # the term and every ancestor back to the ontology root. obonet edges run child -> parent, so a node's
        # graph descendants are its ontology ancestors. Not dfs_successors: its keys are only the nodes which
        # discovered a new node, so an ancestor reached via a second parent path, or the root, was dropped
        try:
            for hpo_term in nx.descendants(hpo_graph, hpo_string) | {hpo_string}:
                if hpo_term in panel_per_hpo:
                    hpo_to_panels[hpo_string].update(panel_per_hpo[hpo_term])
        except (KeyError, NetworkXError):
            # if the HPO term is not in the graph, skip it
            logger.warning(f'HPO term {hpo_string} not found in HPO graph')

    return dict(hpo_to_panels)


def match_participants_to_panels(panelapp_data: PanelApp, hpo_panels: dict, cached_panelapp: DownloadedPanelApp):
    """
    take the two maps of Participants: HPOs, and HPO: Panels
    blend the two to find panels per participant

    For each participant, find any HPO terms which were matched to panels
    for each matched term, add the panel(s) to the participant's private set

    Args:
        panelapp_data (PanelApp): CPG ID to phenotype details
        hpo_panels (dict): lookup of panels per HPO term
        cached_panelapp (DownloadedPanelApp): pre-downloaded PanelApp data, steal versions from here
    """

    forced_panels: set[int] = set(config_retrieve(['GeneratePanelData', 'forced_panels'], []))

    all_panels_in_this_analysis: set[int] = {DEFAULT_PANEL} | forced_panels

    for party_data in panelapp_data.participants.values():
        for hpo_term in party_data.hpo_terms:
            if panel_list := hpo_panels.get(hpo_term.id):
                # add relevant panels for this participant
                party_data.panels.update(panel_list)
                # and add to the collection of all panels
                all_panels_in_this_analysis.update(panel_list)

        if forced_panels:
            # add the forced panels to the participant
            party_data.panels.update(forced_panels)

    for panel in cached_panelapp.versions:
        # check if the panel is in the analysis (i.e. matched to a family)
        if panel.id in all_panels_in_this_analysis:
            # add to the list of panels for this analysis
            panelapp_data.metadata[panel.id] = panel


def get_simple_moi(input_mois: set[str], chrom: str) -> str:
    """
    takes the various PanelApp MOIs, and reduces to a range of cases which can be easily implemented in RD analysis

    Step 1 is finding a simplified MOI for each known PanelApp String
    Step 2 is using the collection of simplified terms to boil this down to one consensus MOI for the gene

    Args:
        input_mois (set[str]): all the MOIs for this gene
        chrom ():
    """

    default = 'Hemi_Bi_In_Female' if chrom in X_CHROMOSOME else 'Biallelic'

    simplified_mois: set[str] = set()

    for input_moi in input_mois:
        # skip over ignore-able MOIs
        if input_moi in IRRELEVANT_MOI:
            continue

        # split each PanelApp MOI into a list of strings
        input_list = input_moi.translate(str.maketrans('', '', punctuation)).split()

        # run a match: case to classify it
        match input_list:
            case ['mitochondrial']:
                simplified_mois.add('Mitochondrial')
            case ['biallelic', *_additional]:
                simplified_mois.add('Biallelic')
            case ['both', *_additional]:
                simplified_mois.add('Mono_And_Biallelic')
            case ['monoallelic', *_additional]:
                if chrom in X_CHROMOSOME:
                    simplified_mois.add('Hemi_Mono_In_Female')
                else:
                    simplified_mois.add('Monoallelic')
            case ['xlinked', *additional] if 'biallelic' in additional:
                simplified_mois.add('Hemi_Bi_In_Female')
            case ['xlinked', *_additional]:
                simplified_mois.add('Hemi_Mono_In_Female')
            case _:
                continue

    # adda default - solves the all-irrelevant or empty-input cases
    if not simplified_mois:
        return default

    # force a combined MOI here
    if 'Biallelic' in simplified_mois and 'Monoallelic' in simplified_mois:
        return 'Mono_And_Biallelic'

    if all(x in simplified_mois for x in ['Hemi_Bi_In_Female', 'Hemi_Mono_In_Female']):
        return 'Hemi_Mono_In_Female'

    # take the more lenient of the gene MOI options
    return sorted(simplified_mois, key=ORDERED_MOIS.index)[0]


def fetch_genes_for_panels(panelapp_data: PanelApp, cached_panelapp: DownloadedPanelApp):
    """
    Now that we know which panels will be in the analysis, get the corresponding genes and consensus MOI for each
    """

    full_set_of_panels: set[int] = set()

    # collect all the panels in the analysis
    for participant_details in panelapp_data.participants.values():
        full_set_of_panels.update(participant_details.panels)

    # now iterate over the entities we know about, and pull them into the panel details object
    # this iteration is partially shared between genes, STRs, and regions
    for obj_type, obj_collection in [
        ('gene', cached_panelapp.genes.values()),
        ('str', cached_panelapp.strs.values()),
        ('region', cached_panelapp.regions.values()),
    ]:
        for obj_data in obj_collection:
            assert isinstance(obj_data, (DownloadedPanelAppStr, DownloadedPanelAppGene, DownloadedPanelAppRegion)), (
                type(obj_data)
            )
            # check if this entity is in any of the panels we are interested in - retain the overlap
            # also enforce the confidence threshold: skip panel associations below the configured level
            eligible_panels = {
                panel_id
                for panel_id, panel_detail in obj_data.panels.items()
                if panel_detail.confidence >= MIN_GENE_CONFIDENCE
            }
            if not (panel_intersection := eligible_panels.intersection(full_set_of_panels)):
                continue

            # collect all the relevant MOIs based on the panels we're using
            # A superpanel may contain several qualifying inheritance modes for one gene.
            # Older caches and single-row associations only carry the panel-level MOI.
            gene_mois = {
                row.moi
                for panel_id in panel_intersection
                for row in (obj_data.panels[panel_id].components or [obj_data.panels[panel_id]])
                if row.confidence >= MIN_GENE_CONFIDENCE
            }

            # get the consensus MOI for this entity
            moi = get_simple_moi(gene_mois, obj_data.chrom)

            if obj_type == 'gene':
                # A downgraded gene can still have a recent first-green date.
                new_panels = {
                    panel_id
                    for panel_id in panel_intersection
                    if obj_data.panels[panel_id].confidence >= GREEN_CONFIDENCE
                    and pendulum.from_format(obj_data.panels[panel_id].date, 'YYYY-MM-DD') > NEW_THRESHOLD
                }

                # add the gene to the panel details object
                panelapp_data.genes[obj_data.ensg] = GeneDetail(
                    symbol=obj_data.symbol,
                    chrom=obj_data.chrom,
                    location=obj_data.location,
                    moi=moi,
                    new=new_panels,
                    panels=panel_intersection,
                    panel_confidences={pid: obj_data.panels[pid].confidence for pid in panel_intersection},
                )
            elif obj_type == 'region':
                assert isinstance(obj_data, DownloadedPanelAppRegion)
                panelapp_data.regions[obj_data.name] = RegionDetail(
                    name=obj_data.name,
                    verbose_name=obj_data.verbose_name,
                    chrom=obj_data.chrom,
                    start=obj_data.start,
                    end=obj_data.end,
                    variant_type=obj_data.variant_type,
                    required_overlap=obj_data.required_overlap,
                    moi=moi,
                    panels=panel_intersection,
                    panel_confidences={pid: obj_data.panels[pid].confidence for pid in panel_intersection},
                )
            else:
                assert isinstance(obj_data, DownloadedPanelAppStr)
                # add the STR to the panel details object
                panelapp_data.strs[obj_data.ensg] = StrDetail(
                    symbol=obj_data.symbol,
                    chrom=obj_data.chrom,
                    location=obj_data.location,
                    name=obj_data.name,
                    moi=moi,
                    panels=panel_intersection,
                    panel_confidences={pid: obj_data.panels[pid].confidence for pid in panel_intersection},
                    normal_repeats=obj_data.normal_repeats,
                    pathogenic_repeats=obj_data.pathogenic_repeats,
                    expansion=obj_data.expansion,
                    repeat_unit=obj_data.repeat_unit,
                )


def update_moi_from_config(
    panelapp_data: PanelApp,
    add_genes: list[dict[str, str]],
):
    """
    Add additional genes from config
    Update the MOI for a gene or genes based on a dictionary of gene: moi

    Args:
        panelapp_data (PanelApp): the gene data to update
        add_genes (list[dict]): entities to add
    """

    logger.info(f'Updating with custom gene content: {add_genes}')

    panelapp_data.metadata[0] = PanelShort(id=0, name='Custom data from Config')

    for gene_data in add_genes:
        # this field is mandatory
        ensg = gene_data['ensg']

        # this field is optional, falling back to a lenient default
        moi = gene_data.get('moi', MOI_FOR_CUSTOM_GENES)

        if moi not in ORDERED_MOIS:
            raise ValueError(f'{moi} for {ensg} is not a valid MOI, choose from {", ".join(ORDERED_MOIS)}')

        # if this is a gene we already know about, update the MOI and add the custom panel ID to associated panels
        if ensg in panelapp_data.genes:
            logger.info(f'From custom data: setting {ensg} MOI to {moi}')
            panelapp_data.genes[ensg].moi = moi
            panelapp_data.genes[ensg].panels.add(CUSTOM_PANEL_ID)
            panelapp_data.genes[ensg].panel_confidences[CUSTOM_PANEL_ID] = CUSTOM_PANEL_CONFIDENCE

        else:
            # if this is a new gene, add it to the dictionary
            # if we have a symbol use it, if it wasn't provided, use ENSG
            panelapp_data.genes[ensg] = GeneDetail(
                symbol=gene_data.get('symbol', f'Custom: {ensg}'),
                moi=moi,
                panels={CUSTOM_PANEL_ID},
                panel_confidences={CUSTOM_PANEL_ID: CUSTOM_PANEL_CONFIDENCE},
                chrom=gene_data.get('chrom', 'chrUnknown'),
                location=gene_data.get('location', 'Unknown'),
            )


def remove_blacklisted_genes(panelapp_data: PanelApp, forbidden_genes: set[str] | None = None):
    """Remove any genes blacklisted in the config."""
    if not forbidden_genes:
        return

    # if any genes are blacklisted in config, remove them here
    genes_to_remove = set(forbidden_genes).intersection(set(panelapp_data.genes.keys()))
    for gene in genes_to_remove:
        del panelapp_data.genes[gene]


def remove_pheno_match_only(panelapp_data: PanelApp, pheno_match: list[str]):
    """
    Using config parameters, identify genes which should only be considered if phenotype-matched.
    Previous behaviour was buggy - genes were only removed if they were exclusively on the Mendeliome.
    This meant that a gene on the Mendeliome _and_ a phenotype-specific panel would be retained in full,
    meaning they could still be applied to a participant in this analysis with only the Mendeliome applied.

    Instead, we check for each gene if it should be reduced to phenotype-match only.
    If the gene is only on the default panel, it's removed entirely.
    If it's on multiple panels, the default panel is removed from the set relevant to this gene.

    The wild 'all' in the phenotype match list applies this to all genes - user request.
    """
    genes_to_remove = set()
    strs_to_remove = set()
    for ensg, gene_details in panelapp_data.genes.items():
        # check for a match to either the ENSG ID or the gene symbol in the list from config
        if any(
            name_value in pheno_match
            for name_value in [
                ensg,
                gene_details.symbol,
                'all',
            ]
        ):
            if gene_details.panels == {DEFAULT_PANEL}:
                genes_to_remove.add(ensg)
            elif DEFAULT_PANEL in gene_details.panels:
                gene_details.panels.remove(DEFAULT_PANEL)

    for ensg, str_details in panelapp_data.strs.items():
        if (
            any(
                name_value in pheno_match
                for name_value in [
                    ensg,
                    str_details.symbol,
                    str_details.name,
                ]
            )
            # initially only analyse STRs with a phenotype match
            or (config_retrieve(['GeneratePanelData', 'pheno_match_strs'], True))
        ):
            if str_details.panels == {DEFAULT_PANEL}:
                strs_to_remove.add(ensg)
            elif DEFAULT_PANEL in str_details.panels:
                str_details.panels.remove(DEFAULT_PANEL)

    panelapp_data.genes = {key: value for key, value in panelapp_data.genes.items() if key not in genes_to_remove}
    panelapp_data.strs = {key: value for key, value in panelapp_data.strs.items() if key not in strs_to_remove}


def main(panel_data: str, output_file: str, pedigree_path: str, hpo_file: str | None = None):
    """
    Loads the pre-downloaded PanelApp content

    If a Cohort and HPO obo file are present, we attempt matching of panels to phenotypes

    Based on all the panels in the analysis, we then fetch the relevant genes and their MOIs

    Args:
        panel_data (str): Path to a monthly cache of PanelApp data, acquired by download_panelapp.py
        output_file (str): Where to write the output file
        pedigree_path (str): Path to a Pedigree, optionally including HPO terms
        hpo_file (str): path to a networkx OBO file containing an HPO ontology tree... or None if you're not using one
    """

    cached_panelapp: DownloadedPanelApp = read_json_from_path(panel_data, return_model=DownloadedPanelApp)

    pedigree = PedigreeParser(pedigree_path)

    # I think we're happy being hard here, we want to force consistent updates of the PanelApp data
    if pendulum.from_format(cached_panelapp.date, 'YYYY-MM-DD') < EXPIRED_DOWNLOAD:
        raise ValueError(
            f'PanelApp data was downloaded on {cached_panelapp.date}, which is over 2 months ago. '
            f'Please refresh the data using the `talos_preparation.nf` sub-workflow, then re-running the Talos WF',
        )

    hpo_graph = None
    hpo_label_lookup = {}
    if hpo_file:
        logger.info('HPO file present, running panel matching algorithm')
        hpo_graph = read_obo(hpo_file, ignore_obsolete=False)
        hpo_label_lookup = {id_: data.get('name') for id_, data in hpo_graph.nodes(data=True)}

    # extract participant metadata from the Cohort, and collect each unique HPO term
    panelapp_data, all_hpos = extract_participant_data_from_pedigree(pedigree=pedigree, hpo_lookup=hpo_label_lookup)

    # chuck in the default Mendeliome metadata
    panelapp_data.metadata = {}
    for panel_entry in cached_panelapp.versions:
        if panel_entry.id == DEFAULT_PANEL:
            panelapp_data.metadata[DEFAULT_PANEL] = panel_entry

    if hpo_graph is not None:
        # match HPO terms to panel IDs
        # returns a lookup of each HPO term in the cohort, and panels it is associated with
        hpo_to_panels = match_hpos_to_panels(
            hpo_panel_map=cached_panelapp.hpos,
            all_hpos=all_hpos,
            hpo_graph=hpo_graph,
        )

        # associate those panels with participants in the cohort
        match_participants_to_panels(panelapp_data, hpo_to_panels, cached_panelapp)

    # now that we have the panels to use, go get them, and assign a single MOI to each gene
    fetch_genes_for_panels(panelapp_data=panelapp_data, cached_panelapp=cached_panelapp)

    # optionally shove in some extra gene content from configuration as a custom panel
    if custom_content := config_retrieve(['PanelApp', 'manual_overrides'], []):
        update_moi_from_config(panelapp_data, custom_content)

    # if any genes are blacklisted in config, remove them here
    if forbidden_genes := config_retrieve(['GeneratePanelData', 'forbidden_genes'], None):
        remove_blacklisted_genes(panelapp_data, forbidden_genes)

    # if any genes require a phenotype match, but didn't find one (only on base panel), remove them from consideration
    if (pheno_match := config_retrieve(['GeneratePanelData', 'require_pheno_match'], [])) or config_retrieve(
        ['GeneratePanelData', 'pheno_match_strs'], True
    ):
        remove_pheno_match_only(panelapp_data, pheno_match)

    # validate and write using pydantic
    valid_cohort_details = PanelApp.model_validate(panelapp_data)
    with open(output_file, 'w', encoding='utf-8') as handle:
        handle.write(valid_cohort_details.model_dump_json(indent=4))


if __name__ == '__main__':
    cli_main()
