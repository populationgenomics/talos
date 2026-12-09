"""
classes and methods shared across reanalysis components

HTTPX requests are backoff-wrapped using tenacity
https://tenacity.readthedocs.io/en/latest/
"""

import json
import re
import statistics
import string
import zoneinfo
from collections import defaultdict
from datetime import datetime
from functools import cache
from itertools import chain, combinations, combinations_with_replacement, islice
from random import choices
from typing import TYPE_CHECKING, Any, NamedTuple

import httpx
from cloudpathlib.anypath import to_anypath
from loguru import logger
from mendelbrot.bcftools_interpreter import TYPES_RE, classify_change
from mendelbrot.pedigree_parser import PedigreeParser
from numpy import isnan
from tenacity import retry, retry_if_exception_type, stop_after_attempt, wait_exponential_jitter

from talos.config import config_retrieve
from talos.models import (
    VARIANT_MODELS,
    Coordinates,
    DownloadedPanelApp,
    PanelApp,
    ReportVariant,
    ResultData,
    ShortTandemRepeat,
    SmallVariant,
    StructuralVariant,
    lift_up_model_version,
    translate_category,
)
from talos.static_values import get_granular_date
from talos.vcf_streaming import normalise_chrom

if TYPE_CHECKING:
    import cyvcf2


HOMREF: int = 0
HETALT: int = 1
UNKNOWN: int = 2
HOMALT: int = 3

TWO = 2
THREE = 3

# in cyVCF2, these ints represent HOMREF, and UNKNOWN
BAD_GENOTYPES: set[int] = {HOMREF, UNKNOWN}


class Carriers(NamedTuple):
    """Samples with a call on a single variant; indices are positions in the VCF sample list."""

    het: set[str]
    hom: set[str]
    indices: list[int]


PHASE_SET_DEFAULT = -2147483648
# no comp-hets on Y or mito: hemizygous/haploid. X is handled per sample - female pairs are kept, male pairs skipped
NO_COMP_HET_CHROMS = {'Y', 'MT', 'M'}
X_CHROMOSOME = {'X'}
# the mito contig name, as returned by vcf_streaming.normalise_chrom
MITO_CHROM = 'M'

TIMEZONE = zoneinfo.ZoneInfo('Australia/Brisbane')
TODAY = datetime.now(tz=TIMEZONE).strftime('%Y-%m-%d_%H:%M')

# most lenient to most conservative
# usage = if we have two MOIs for the same gene, take the broadest
ORDERED_MOIS = ['Mono_And_Biallelic', 'Monoallelic', 'Hemi_Mono_In_Female', 'Hemi_Bi_In_Female', 'Biallelic']
IRRELEVANT_MOI = {'unknown', 'other'}

DATE_RE = re.compile(r'\d{4}-\d{2}-\d{2}')

# this just saves some typing
MEMBER_LOOKUP_DICT = {'0': None}

DOI_URL = 'https://doi.org/'

# we've noted some instances where we failed the whole process due to failure to parse phase data
# don't fail, just suggest that someone raises an issue on github, but only print this message once
PHASE_BROKEN: bool = False

# not in use yet, if we want to reduce the number of TranscriptConsequence entries we store, this is a good start
BORING_CONSEQUENCES = ['downstream_gene_variant', 'intron_variant', 'upstream_gene_variant']

STR_RANGE = re.compile(r'min(?P<min>[0-9]+)max(?P<max>[0-9]+)$')

# numerical confidence for a green Gene in PanelApp
GREEN_CONFIDENCE = 3


def parse_mane_json_to_dict(mane_json: str) -> dict:
    """
    Read the MANE JSON and filter it to the relevant fields

    Returns:
        a dictionary of {Symbol: ID}
    """

    json_dict = read_json_from_path(mane_json)

    return {entry['symbol']: entry['ensg'] for entry in json_dict.values()}


def get_random_string(length: int = 6) -> str:
    """
    get a random string of a pre-determined leng`th

    Returns:
        A random string comprised of upper-case letters and numbers
    """
    return ''.join(choices(string.ascii_uppercase + string.digits, k=length))


def chunks(iterable, chunk_size):
    """
    Yield successive n-sized chunks from an iterable

    Args:
        iterable (): any iterable - tuple, str, list, set
        chunk_size (): size of intervals to return

    Returns:
        intervals of requested size across the collection
    """

    if isinstance(iterable, set):
        iterable = list(iterable)

    for i in range(0, len(iterable), chunk_size):
        yield iterable[i : (i + chunk_size)]


def generator_chunks(generator, size):
    """
    Iterates across a generator, returning specifically sized chunks

    Args:
        generator (): any generator or method implementing yield
        size (): size of iterator to return

    Returns:
        a subset of the generator results
    """
    iterator = iter(generator)
    for first in iterator:
        yield list(chain([first], islice(iterator, size - 1)))


CATEGORY_PREFIXES = ('categoryboolean', 'categorysample', 'categorydetails')


def category_name(key: str) -> str | None:
    """The category name in a lower-cased INFO key (categorysampledenovo -> denovo), None if it isn't a category."""
    for prefix in CATEGORY_PREFIXES:
        if key.startswith(prefix):
            return key.removeprefix(prefix)
    return None


@cache
def get_categories_translated(conf_string: str = 'support_categories') -> set[str]:
    """One central method to parse categories from config."""
    support_categories = {word.lower() for word in config_retrieve(['ValidateMOI', conf_string], [])}
    support_categories.update({translate_category(x) for x in support_categories})
    return support_categories


@cache
def get_exomiser_rank_threshold() -> int:
    """Config constant, resolved once - the raw lookup was previously repeated per variant."""
    return config_retrieve(['ValidateMOI', 'exomiser_rank_threshold'], 2)


@cache
def get_de_novo_thresholds() -> tuple[int, float]:
    """Config constants (min_alt_depth, min_child_ab), resolved once."""
    return (
        config_retrieve(['RunSmallFiltering', 'de_novo', 'min_alt_depth'], 5),
        config_retrieve(['RunSmallFiltering', 'de_novo', 'min_child_ab'], 0.20),
    )


@cache
def get_csq_string_fields() -> tuple[str, ...]:
    """The configured BCSQ field names, resolved once."""
    return tuple(config_retrieve(['RunSmallFiltering', 'csq_string']))


@retry(
    stop=stop_after_attempt(3),
    wait=wait_exponential_jitter(initial=1, max=5, exp_base=2),
    retry=retry_if_exception_type(
        (
            httpx.ReadTimeout,
            httpx.ConnectError,
            httpx.TooManyRedirects,
            httpx.RequestError,
        ),
    ),
    reraise=True,
)
def get_json_response(url):
    """
    takes a request URL, checks for healthy response, returns the JSON
    For this purpose we only expect a dictionary return
    List use-case (activities endpoint) no longer supported

    for backoff handling I'm using the tenacity library

    Args:
        url (str): URL to retrieve JSON format data from

    Returns:
        the JSON response from the endpoint
    """
    response = httpx.get(url, headers={'Accept': 'application/json'}, timeout=60, follow_redirects=True)
    if response.is_success:
        return response.json()
    raise ValueError('The JSON response could not be parsed successfully')


def get_phase_data(
    samples: list[str],
    var: 'cyvcf2.Variant',
    carrier_indices: list[int],
) -> dict[str, dict[int, str]]:
    """
    read phase data from this variant

    we tolerate a variety of failures, the worst case scenario is that we have no phase data
    PS - PhaseSet
    PID/PGT - PhaseID/PhaseGenotype

    No other phase types are currently supported

    Args:
        samples (list[str]): all samples in the VCF
        var (cyvcf2.Variant):
        carrier_indices (list[int]): positions of samples with a call - phase is only ever consulted
            for carriers (comp-het pairing), so the cohort-wide arrays are read at these positions only
    """

    global PHASE_BROKEN

    phased_dict: dict[str, dict[int, str]] = defaultdict(dict)

    # check we have relevant attributes in the variant format fields
    if not (carrier_indices and any(x in var.FORMAT for x in ['PS', 'PGT', 'PID'])):
        return dict(phased_dict)

    # read the cohort-wide arrays once, then index them at the carrier positions
    # this might need to store the exact genotype too
    # i.e. 0|1 and 1|0 can be in the same phase-set
    # but are un-phased variants
    try:
        if 'PS' in var.FORMAT:
            phase_values = var.format('PS')
            genotypes = var.genotypes
            for index in carrier_indices:
                sample = samples[index]
                phase = int(phase_values[index][0])
                genotype = genotypes[index]
                # cyvcf2.Variant holds two ints, and a bool for biallelic calls
                # but only one int and a bool for hemi
                if len(genotype) == THREE:
                    allele_1, allele_2, phased = genotype
                    gt = f'{allele_1}|{allele_2}'
                elif len(genotype) == TWO:
                    allele_1, phased = genotype
                    gt = f'{allele_1}'
                else:
                    raise ValueError(f'Unexpected genotype length: {len(genotype)}: {genotype}')

                if not phased:
                    continue

                # phase set is a number
                if phase != PHASE_SET_DEFAULT:
                    phased_dict[sample][phase] = gt

        elif all(attr_name in var.FORMAT for attr_name in ['PGT', 'PID']):
            logger.info('Failed to find PS phase attributes')
            try:
                # retry using PGT & PID
                phase_gts = var.format('PGT')
                phase_ids = var.format('PID')
                for index in carrier_indices:
                    sample = samples[index]
                    phase_gt = phase_gts[index]
                    phase_id = phase_ids[index]
                    if phase_gt != '.' and phase_id != '.':
                        phased_dict[sample][phase_id] = phase_gt

            except KeyError as ke2:
                logger.info('Failed to determine phase information using PID and PGT')
                raise ke2
        elif not PHASE_BROKEN:
            logger.info('Found no PS phase attributes (known formats are PS, PGT/PID)')
            PHASE_BROKEN = True

    except (KeyError, ValueError):
        if not PHASE_BROKEN:
            logger.info('Failed to correctly parse known phase attributes using existing methods')
            logger.info(
                'Please post an issue on the Talos GitHub Repo with the VCF FORMAT lines and descriptions',
            )
        PHASE_BROKEN = True

    return dict(phased_dict)


def organise_exomiser(
    info_dict: dict[str, Any],
    rank_threshold: int | None = None,
):
    """
    method dedicated to handling the new exomiser annotations

    If present, these are in a condensed format of PROBAND_RANK_MOI, delimited by "::" e.g.
    "PROBAND1_29_AR::PROBAND2_26_AR::PROBAND3_23_AR"

    When parsing this, we optionally filter to only the top-n ranked results

    Args:
        info_dict ():
        rank_threshold (int | None): if present, only retain results above this rank
    """

    info_dict['categorysampleexomiser'] = []

    # this becomes a dict of dicts - Family, MOI, rank
    info_dict['exomiser'] = defaultdict(dict)

    # if completely absent, the 'samples' category annotation is an empty set
    if 'categorydetailsexomiser' not in info_dict:
        return

    # pop off the exomiser details
    exomiser_details = info_dict.pop('categorydetailsexomiser')

    if exomiser_details == 'missing':
        return

    # split the string into a list of strings, iterate over the list
    for each_exomiser in exomiser_details.split('::'):
        # split the string into its component parts
        sam_id, rank, moi = each_exomiser.split('_')

        # swap that rank to an int
        rank_int: int = int(rank)

        # optionally, filter by a threshold rank
        if rank_threshold and rank_int > rank_threshold:
            continue

        info_dict['exomiser'][sam_id][moi] = rank_int

    # keep the sample-type category for use in "is this variant labelled for this sample" checks
    # it's not exact - we need the pedigree for this to work at all
    # and there is the potential for catching family members without the variant
    info_dict['categorysampleexomiser'] = list(info_dict['exomiser'].keys())


def polish_exomiser_results(results: ResultData) -> None:
    """
    now that we have all the per-participant events, we pare back any exomiser content in the variant info
    field to be exclusively those relevant to each sample

    Args:
        results (ResultData): the results object to be updated
    """
    # iterate over the samples in the results part of the data model
    for sample, content in results.results.items():
        # for each variant
        for var in content.variants:
            # if this sample had exomiser ratings
            if 'exomiser' in var.categories and isinstance(var.var_data.info['exomiser'], defaultdict):
                # pull out the exomiser section specific to this sample
                exomiser_section = var.var_data.info['exomiser'][sample]
                # shove them in a list of strings
                var.var_data.info['exomiser'] = [f'{moi}:{rank}' for moi, rank in exomiser_section.items()]
            else:
                # if it wasn't categorised for this sample, empty list
                var.var_data.info['exomiser'] = []


def organise_pm5(info_dict: dict[str, Any]):
    """
    method dedicated to handling the new pm5 annotations

    e.g. categorydetailsPM5=27037::Pathogenic::1+27048::Pathogenic::1;
    1. break into component allele data

    Returns:
        None, updates self. attributes
    """

    if 'categorydetailspm5' not in info_dict:
        return

    pm5_content = info_dict.pop('categorydetailspm5')

    # nothing to do here
    if pm5_content == 'missing':
        info_dict['categorybooleanpm5'] = 0
        return

    # current clinvar annotation, if any
    current_clinvar = str(info_dict.get('clinvar_allele', 'not_this'))

    # instantiate a dict to store csq-matched results
    pm5_data = {}

    # break the strings into a set
    pm5_strings = set(pm5_content.split('+'))
    for clinvar_entry in pm5_strings:
        # fragment each entry
        allele_id, stars = clinvar_entry.split('::')

        # never consider the exact match, pm5 is always separate
        if allele_id == current_clinvar:
            continue

        # if non-self, add to the dict
        pm5_data[allele_id] = stars

    # case where no non-self alleles were found
    # assigning False and not-assigning are equivalent, just return
    if pm5_data:
        # set boolean category and specific data
        info_dict['categorybooleanpm5'] = 1
        info_dict['pm5_data'] = pm5_data

    else:
        info_dict['categorybooleanpm5'] = 0


def parse_str_disease_details(detail_string: str) -> dict[str, dict[str, str | tuple[int, int] | None]]:
    """
    Parse the pipe-delimited disease details for this sample & locus.
    Each block is in the format "Disease__MOI__NormalRange__IntermediateRange__PathogenicThreshold".
    Ranges can be missing: "."
    Other values can be missing: "NA"

    Args:
        detail_string: the single pipe-delimited String

    Returns:
        dict of each disease name and its related thresholds and ranges
    """

    results: dict[str, dict] = {}

    # missing value = no details, return an empty dict
    if detail_string == '.':
        return results

    # parse each disease's data separately
    for disease_block in detail_string.split('|'):
        # split up the formatted string
        gene, moi, norm, inter, pathogenic = disease_block.split('__')

        # try and detect the normal and intermediate ranges
        normal_range: tuple[int, int] | None = None
        if matchy := re.match(STR_RANGE, norm):
            normal_range = (int(matchy.group('min')), int(matchy.group('max')))

        inter_range: tuple[int, int] | None = None
        if matchy := re.match(STR_RANGE, inter):
            inter_range = (int(matchy.group('min')), int(matchy.group('max')))

        # build the
        results[gene] = {
            'moi': moi,
            'norm': normal_range,
            'inter': inter_range,
            'pathogenic': pathogenic,
        }

    return results


def organise_de_novo(info_dict: dict[str, Any], alt_depths: dict[str, int], ab_ratios: dict[str, float]) -> None:
    """
    apply some late checking on de novo attributes
    if some of the het/hom samples are identified as de novo, but fail AB/alt depth test, strip that rating

    Args:
        info_dict: the key.lower(): value mapping from the INFO field of this VCF row
        alt_depths: parsed {ID: int} dictionary of all sample alt depths
        ab_ratios: parsed {ID: float} dictionary of all sample AB ratios
    """

    # no de novos, no problem
    if not info_dict.get('categorysampledenovo'):
        return

    de_novo_min_alt, de_novo_min_ab = get_de_novo_thresholds()

    to_pop: list[str] = []
    for sample_id in info_dict['categorysampledenovo']:
        if alt_depths[sample_id] < de_novo_min_alt or ab_ratios[sample_id] < de_novo_min_ab:
            to_pop.append(sample_id)

    # if we detected any failing samples against these rules, fish them out
    if to_pop:
        logger.debug(f'Removing de novo status for {len(to_pop)} samples: {", ".join(to_pop)}')
        info_dict['categorysampledenovo'] = [sam for sam in info_dict['categorysampledenovo'] if sam not in to_pop]


def create_str_variant(
    var: 'cyvcf2.Variant',
    samples: list[str],
    ped_samples: set[str],
) -> ShortTandemRepeat | None:
    """Takes a variant row from an STR 'joint-call', and parses into a Variant object."""

    ignored_categories = get_categories_translated('ignore_categories')
    if 'str' in ignored_categories:
        return None

    coordinates = Coordinates(chrom=var.CHROM.replace('chr', ''), pos=var.POS, ref='STR', alt=var.ID)

    # parse the info dict, and shove in a recognisable category label
    boolean_categories = ['categorybooleanstr']
    info: dict[str, Any] = {x.lower(): y for x, y in var.INFO} | {'categorybooleanstr': 1}

    if info.get('locus') in config_retrieve(['ValidateMOI', 'noisy_strs'], []):
        return None

    # shuffle the gene ID (ENSG) to match the location Hail classifiers put it
    info['gene_id'] = info.pop('gene')

    carriers = get_non_ref_samples(variant=var, samples=samples, ped_samples=ped_samples)
    het_samples, hom_samples = carriers.het, carriers.hom

    # no samples with an STR call, reject the whole variant row
    if not (het_samples or hom_samples):
        return None

    # get repeat counts for each sample with a variant call
    vcf_repcn = dict(zip(samples, var.format('REPCN'), strict=True))

    disease_details = dict(zip(samples, var.format('DISEASE_DETAILS'), strict=True))

    # dictionary to record repeat counts for called variants - tuple of length 1 | 2
    repeat_counts: dict[str, tuple[int, int] | tuple[int]] = {}
    sample_disease_details: dict = {}
    for sample_id in het_samples | hom_samples:
        # strip out numpy.nan(float64) values, cast the real values as floats
        repeat_counts[sample_id] = tuple(int(value) for value in vcf_repcn[sample_id] if ~isnan(value))  # type: ignore[assignment]
        sample_disease_details[sample_id] = parse_str_disease_details(disease_details[sample_id])

    return ShortTandemRepeat(
        coordinates=coordinates,
        locus=var.ID,
        info=info,
        het_samples=het_samples,
        hom_samples=hom_samples,
        boolean_categories=boolean_categories,
        ignored_categories=ignored_categories,
        support_categories=get_categories_translated(),
        sample_repeats=repeat_counts,
        sample_repeat_details=sample_disease_details,
    )


def create_small_variant(
    var: 'cyvcf2.Variant',
    samples: list[str],
    ped_samples: set[str],
) -> SmallVariant | None:
    """Takes a small variant and creates a Model from it."""

    coordinates = Coordinates(chrom=var.CHROM.replace('chr', ''), pos=var.POS, ref=var.REF, alt=var.ALT[0])
    info: dict[str, Any] = {x.lower(): y for x, y in var.INFO} | {'var_link': coordinates.string_format}

    carriers = get_non_ref_samples(variant=var, samples=samples, ped_samples=ped_samples)
    het_samples, hom_samples = carriers.het, carriers.hom

    # organise PM5
    organise_pm5(info)

    # organise the exomiser data, if present. By default, only retain the top 2 ranked results
    organise_exomiser(info, rank_threshold=get_exomiser_rank_threshold())

    # optionally - ignore some categories from this analysis. Super flexible, lower case and a translated version.
    ignored_categories = get_categories_translated('ignore_categories')

    # drop ignored categories before any are parsed. Left in place, an ignored categorysample value is never split
    # from its raw string, and organise_de_novo would iterate that string's characters as sample IDs
    info = {key: value for key, value in info.items() if category_name(key) not in ignored_categories}

    boolean_categories = [key for key in info if key.startswith('categoryboolean')]
    sample_categories = [key for key in info if key.startswith('categorysample')]

    # overwrite with true booleans
    for cat in boolean_categories:
        info[cat] = info.get(cat, 0) == 1

    # sample categories are a list of strings or 'missing'
    for sam_cat in sample_categories:
        if isinstance(info[sam_cat], str):
            info[sam_cat] = info[sam_cat].split(',') if info[sam_cat] != 'missing' else []
        elif isinstance(info[sam_cat], list):
            info[sam_cat] = info[sam_cat]
        elif isinstance(info[sam_cat], set):
            info[sam_cat] = list(info[sam_cat])

    phased = get_phase_data(samples, var, carriers.indices)

    # only keep these where the sample has a variant - the majority of samples have empty data, and we don't use it
    # if we require depths/ratios/etc. for WT samples, revisit this
    # slice the cohort-wide genotype arrays at the carrier positions instead of iterating every sample
    carrier_names = [samples[index] for index in carriers.indices]
    depths: dict[str, int] = dict(zip(carrier_names, var.gt_depths[carriers.indices].tolist(), strict=True))
    alt_depths: dict[str, int] = dict(
        zip(carrier_names, var.gt_alt_depths[carriers.indices].tolist(), strict=True),
    )
    ab_ratios: dict[str, float] = dict(
        zip(carrier_names, var.gt_alt_freqs[carriers.indices].tolist(), strict=True),
    )

    # requires use of AB ratios and alt depths, may preclude the use of this variant if no categories remain
    organise_de_novo(info, alt_depths, ab_ratios)

    # check for at least one remaining category after PM5/Exomiser/DeNovo/other processing, else None
    # this isn't a sample-specific check, just a check that there's anything left worth classifying on
    if not (any(info[cat] for cat in boolean_categories) or any(info[cat] for cat in sample_categories)):
        return None

    transcript_consequences = extract_csq(csq_contents=info.pop('csq', ''))

    return SmallVariant(
        coordinates=coordinates,
        info=info,
        het_samples=het_samples,
        hom_samples=hom_samples,
        boolean_categories=boolean_categories,
        sample_categories=sample_categories,
        ignored_categories=ignored_categories,
        support_categories=get_categories_translated(),
        phased=phased,
        alt_depths=alt_depths,
        depths=depths,
        ab_ratios=ab_ratios,
        transcript_consequences=transcript_consequences,
    )


def create_structural_variant(var: 'cyvcf2.Variant', samples: list[str], ped_samples: set[str]) -> StructuralVariant:
    """
    takes an SV and creates a Model from it
    far less complicated than the SmallVariant model

    Args:
        var ():
        samples ():
        ped_samples (set[str]): all sample IDs present in the Pedigree
    """

    # variant link for SVs is the RSID value
    info: dict[str, Any] = {x.lower(): y for x, y in var.INFO} | {'var_link': var.ID}

    # valid processing of inter-chromosomal SVs
    if all(attribute in info for attribute in ('chr2', 'end2')):
        info['svlen'] = f'{info["chr2"]}:{info["end2"]}'

    coordinates = Coordinates(
        chrom=var.CHROM.replace('chr', ''), pos=var.POS, ref=var.ALT[0], alt=str(info.get('svlen', '.'))
    )

    carriers = get_non_ref_samples(variant=var, samples=samples, ped_samples=ped_samples)

    # set the class attributes
    boolean_categories = [key for key in info if key.startswith('categoryboolean')]

    # overwrite with true booleans
    for cat in boolean_categories:
        info[cat] = info.get(cat, 0) == 1

    return StructuralVariant(
        coordinates=coordinates,
        info=info,
        het_samples=carriers.het,
        hom_samples=carriers.hom,
        boolean_categories=boolean_categories,
    )


# CompHetDict structure: {sample: {variant_string: [variant, ...]}}
# sample: string, e,g, CGP12345
CompHetDict = dict[str, dict[str, list[VARIANT_MODELS]]]
GeneDict = dict[str, list[VARIANT_MODELS]]


def canonical_contigs_from_vcf(reader) -> set[str]:
    """
    read the header fields from the VCF handle
    return a set of all 'canonical' contigs

    chrM is deliberately excluded: mito variants only come from the dedicated mito VCF (gather_gene_dict_from_mito),
    matching MakeScatterRegions, which drops chrM from the small-variant shards

    Args:
        reader (cyvcf2.VCFReader):
    """

    # contig matching regex - remove all HLA/decoy/unknown/mito
    contig_re = re.compile(r'^(chr)?[0-9XY]{1,2}$')

    return {
        contig['ID']
        for contig in reader.header_iter()
        if contig['HeaderType'] == 'CONTIG' and re.match(contig_re, contig['ID'])
    }


def gather_gene_dict_from_contig(
    contig: str,
    variant_sources: dict[str, 'cyvcf2.VCFReader'],
    panelapp: PanelApp,
    ped_samples: set[str],
) -> GeneDict:
    """
    takes a cyvcf2.VCFReader instance, and a specified chromosome
    iterates over all variants in the region, and builds a lookup

    optionally takes a second VCF and incorporates into same dict

    Args:
        contig (): contig name from VCF header
        variant_sources (): dict mapping each variant type to a VCF reader instance
                            known types: small, sv, str. A 'mito' source is ignored here,
                            see gather_gene_dict_from_mito
        panelapp (PanelApp): PanelApp details parsed for this run
        ped_samples (set[str]): set of samples present in the Pedigree

    Returns:
        A lookup in the form
        {
            gene1: [var1, var2],
            gene2: [var3],
            ...
        }
    """

    if bl_file := config_retrieve(['GeneratePanelData', 'blacklist'], ''):
        blacklist = read_json_from_path(bl_file, default=[])
    else:
        blacklist = []

    if not isinstance(blacklist, list):
        raise TypeError(f'Blacklist should be a list: {blacklist}')

    # a dict to allow lookup of variants on this whole chromosome
    contig_variants = 0
    contig_dict = defaultdict(list)

    # iterate over all variants on this contig and store by unique key
    small_samples = variant_sources['small'].samples
    for variant in variant_sources['small'](contig):
        if (small_variant := create_small_variant(var=variant, samples=small_samples, ped_samples=ped_samples)) is None:
            continue

        if small_variant.coordinates.string_format in blacklist:
            logger.info(f'Skipping blacklisted variant: {small_variant.coordinates.string_format}')
            continue
        contig_variants += 1
        contig_dict[small_variant.info['gene_id']].append(small_variant)

    # parse the SV VCF if provided, but not a necessary part of processing
    if variant_sources.get('sv'):
        sv_samples = variant_sources['sv'].samples
        structural_variants = 0
        for variant in variant_sources['sv'](contig):
            structural_variant = create_structural_variant(var=variant, samples=sv_samples, ped_samples=ped_samples)
            structural_variants += 1
            contig_dict[structural_variant.info['gene_id']].append(structural_variant)
        logger.info(f'Contig {contig} contained {structural_variants} SVs')

    # parse STR VCF if provided
    if variant_sources.get('str'):
        # limit STRs to PanelApp green-evidence accepted repeat disorder genes
        str_samples = variant_sources['str'].samples
        str_variants = 0
        for variant in variant_sources['str'](contig):
            if str_var := create_str_variant(var=variant, samples=str_samples, ped_samples=ped_samples):
                # skip any which aren't accepted in PanelApp's repeat disorders panel
                if str_var.info['gene_id'] not in panelapp.strs:
                    continue

                str_variants += 1
                contig_dict[str_var.info['gene_id']].append(str_var)

        logger.info(f'Contig {contig} contained {str_variants} STRs')

    logger.info(f'Contig {contig} contained {contig_variants} variants, in {len(contig_dict)} genes')

    return contig_dict


def gather_gene_dict_from_mito(mito_reader: 'cyvcf2.VCFReader', ped_samples: set[str]) -> GeneDict:
    """
    Read every variant in the labelled mito VCF into a gene lookup.

    The whole file is streamed rather than fetched by contig name, so this doesn't depend on the mito contig being
    declared in the small-variant VCF header, on how it's named (chrM/MT/M), or on an index

    Args:
        mito_reader (cyvcf2.VCFReader): the labelled mito VCF
        ped_samples (set[str]): set of samples present in the Pedigree

    Returns:
        {gene: [var1, var2], ...}
    """

    mito_dict: GeneDict = defaultdict(list)
    mito_samples = mito_reader.samples
    mito_variants = 0
    off_contig = 0
    for variant in mito_reader:
        if normalise_chrom(variant.CHROM) != MITO_CHROM:
            off_contig += 1
            continue

        if mito_var := create_small_variant(var=variant, samples=mito_samples, ped_samples=ped_samples):
            mito_variants += 1
            mito_dict[mito_var.info['gene_id']].append(mito_var)

    if off_contig:
        logger.warning(f'Mito VCF contained {off_contig} non-mitochondrial records, ignored')

    logger.info(f'Mito VCF contained {mito_variants} variants, in {len(mito_dict)} genes')

    return mito_dict


def read_json_from_path(read_path: str | None = None, default: Any = None, return_model: Any = None) -> Any:
    """
    take a path to a JSON file, read into an object
    if the path doesn't exist - return the default object
    uses cloudpath to be deployment agnostic

    Args:
        read_path (str): where to read from - if None... will return the value "default"
        default (Any):
        return_model (pydantic Models): any Model to read/validate as

    Returns:
        either the object from the JSON file, or None
    """

    if read_path is None:
        logger.error('read_json_from_path was passed the path "None"')
        return default

    assert isinstance(read_path, str)
    read_anypath = to_anypath(read_path)

    if not read_anypath.exists():
        logger.error(f'{read_path} did not exist')
        return default

    with read_anypath.open() as handle:
        json_data = json.load(handle)
        if return_model:
            # potentially walk-up model version
            model_data = lift_up_model_version(json_data, return_model)
            return return_model.model_validate(model_data)
        return json_data


def get_non_ref_samples(
    variant: 'cyvcf2.Variant',
    samples: list[str],
    ped_samples: set[str],
) -> Carriers:
    """
    For this variant, find all samples with a call. cyvcf2 uses 0,1,2,3==HOM_REF, HET, UNKNOWN, HOM_ALT.
    Returns het sample IDs, hom sample IDs, and the carrier positions in the sample list - downstream
    genotype-array reads (depths, ratios, phase) are restricted to those positions
    """
    het_samples = set()
    hom_samples = set()
    indices: list[int] = []

    # this iteration is based on the cyvcf2 representations
    for index, (sam, genotype_int) in enumerate(zip(samples, variant.gt_types, strict=True)):
        # remove any participants we don't have pedigree data for
        if sam not in ped_samples:
            continue

        if genotype_int in BAD_GENOTYPES:
            continue
        if genotype_int == HETALT:
            het_samples.add(sam)
        if genotype_int == HOMALT:
            hom_samples.add(sam)
        indices.append(index)

    return Carriers(het=het_samples, hom=hom_samples, indices=indices)


def extract_csq(csq_contents: str) -> list[dict]:
    """Handle extraction of the CSQ entries based on string in config."""

    # allow for no CSQ data, i.e. splice variant
    if not csq_contents:
        return []

    # break mono-CSQ-string into components
    csq_categories = get_csq_string_fields()

    # iterate over all consequences, and make each into a dict
    txc_dicts = [dict(zip(csq_categories, each_csq.split('|'), strict=True)) for each_csq in csq_contents.split(',')]

    # update this String to be either a float, or missing
    # missing is '' not None: the SmallVariant model doesn't accept None, and mito consequences never carry a score
    for each_dict in txc_dicts:
        am_path = each_dict.get('am_pathogenicity')
        each_dict['am_pathogenicity'] = float(am_path) if am_path else ''  # type: ignore[assignment]

        # update the BCFtools amino acid change with an HGVS reinterpretation
        csq_string = str(each_dict['consequence'])
        if (type_match := TYPES_RE.match(csq_string)) and (aa := each_dict.get('amino_acid_change')):
            each_dict['amino_acid_change'] = classify_change(
                aa,
                consequence=type_match[0],
            )

    return txc_dicts


def find_comp_hets(var_list: list[VARIANT_MODELS], pedigree: PedigreeParser) -> CompHetDict:
    """
    Find compound het pairs, variants provided in the format [var1, var2, ...]

    generates pair content in the form
    {
        sample: {
            var_as_string: [partner_variant, ...],
        }
    }
    """

    # create an empty dictionary
    comp_het_results: CompHetDict = defaultdict(dict)

    # use combinations_with_replacement to find all gene pairs
    for var_1, var_2 in combinations_with_replacement(var_list, 2):
        assert var_1.coordinates.chrom == var_2.coordinates.chrom

        if (var_1.coordinates == var_2.coordinates) or var_1.coordinates.chrom in NO_COMP_HET_CHROMS:
            continue

        # iterate over any samples with a het overlap
        for sample in var_1.het_samples.intersection(var_2.het_samples):
            phased = False

            # don't assess male compound hets on sex chromosomes
            if pedigree.participants[sample].sex == 1 and var_1.coordinates.chrom in X_CHROMOSOME:
                continue

            # check for both variants being in the same phase set
            if sample in var_1.phased and sample in var_2.phased:
                # check for presence of the same phase set
                for phase_set in [ps for ps in var_1.phased[sample] if ps in var_2.phased[sample]]:
                    if var_1.phased[sample][phase_set] == var_2.phased[sample][phase_set]:
                        phased = True
            if not phased:
                comp_het_results[sample].setdefault(var_1.coordinates.string_format, []).append(var_2)
                comp_het_results[sample].setdefault(var_2.coordinates.string_format, []).append(var_1)

    return comp_het_results


def annotate_variant_dates_using_prior_results(results: ResultData, previous_results: ResultData | None = None):
    """
    loads the most recent prior result set (if it exists)
    annotates previously seen variants with the most recent date seen
    write two files (total, and latest - previous)

    Args:
        results (ResultData): the results produced during this run
        previous_results (ResultData | None): optional, results of a previous analysis to build on

    Returns:
        None, but if previous results are provided, updates the results in place

    """

    if previous_results is None:
        logger.info('No previous results provided, saving with current dates only')
        return

    # for every sample-variant in both datasets, check for new categories, and adjust all dates accordingly
    # bonus behaviour, if a prev. variant is not present in the current results, insert with found_in_current_run=False
    for sample, content in results.results.items():
        # this variant was absent from previous analysis, or was newly added in this run
        if sample not in previous_results.results:
            continue

        # one variant can be reported once per MOI (e.g. X_Male and X_Dominant), so a coordinate can carry several
        # results in either run - group both sides by coordinate, never assume one result per variant
        new_vars: dict[str, list[ReportVariant]] = defaultdict(list)
        for new_var in content.variants:
            new_vars[new_var.var_data.coordinates.string_format].append(new_var)

        old_vars: dict[str, list[ReportVariant]] = defaultdict(list)
        for old_var in previous_results.results[sample].variants:
            old_vars[old_var.var_data.coordinates.string_format].append(old_var)

        for coord, old_results in old_vars.items():
            # we didn't recover this variant in the current run - insert it into new results, marking as not found
            if coord not in new_vars:
                for old_var in old_results:
                    old_var.categories = {translate_category(key): val for key, val in old_var.categories.items()}
                    old_var.found_in_current_run = False
                    old_var.clinvar_increase = False
                    old_var.confidence_increase = False
                    content.variants.append(old_var)
                continue

            # every current result for this variant inherits the full history, from all of its prior results
            history = _combine_prior_results(old_results)
            for new_var in new_vars[coord]:
                _carry_history_forward(new_var, history)

                # support variants are specific to one MOI (e.g. a comp-het partner), so only carry them between
                # results with the same MOI - falling back to all prior results if no MOI matches
                same_moi = [old_var for old_var in old_results if old_var.reasons == new_var.reasons] or old_results

                # not recording this as an updated date - a new supporting variant is given
                # today's date, so no need to change the date on both events. More useful to separate
                # the date of the 'primary' and date of the new 'secondary'
                for old_var in same_moi:
                    new_var.support_vars.update(old_var.support_vars)


def _combine_prior_results(old_results: list[ReportVariant]) -> ReportVariant:
    """
    Fold every prior result for one sample-variant into a single history record. Takes the earliest date for each
    category, the earliest phenotype match & newly-green dates, and the highest ClinVar stars & panel confidence.

    Args:
        old_results (list[ReportVariant]): all results at one coordinate for one sample, from the previous run

    Returns:
        a copy of the first result, with the history fields combined across all the results
    """
    history = old_results[0].model_copy(deep=True)
    history.categories = {}

    for old_var in old_results:
        for cat, date in old_var.categories.items():
            cat_name = translate_category(cat)
            history.categories[cat_name] = min(date, history.categories.get(cat_name, date))

        if old_var.newly_green_date:
            history.newly_green_date = min(filter(None, [history.newly_green_date, old_var.newly_green_date]))

        if old_var.date_of_phenotype_match:
            history.date_of_phenotype_match = min(
                filter(None, [history.date_of_phenotype_match, old_var.date_of_phenotype_match]),
            )

        if old_var.clinvar_stars is not None:
            history.clinvar_stars = max(history.clinvar_stars or 0, old_var.clinvar_stars)

        history.max_confidence = max(history.max_confidence, old_var.max_confidence)

    return history


def _carry_history_forward(new_var: ReportVariant, old_var: ReportVariant) -> None:
    """
    Update the dates and flags on a result from the current run, using the history of the same variant.

    Args:
        new_var (ReportVariant): result from the current run, updated in place
        old_var (ReportVariant): the combined prior history for the same sample-variant
    """

    # categories seen before keep their original date
    for cat, date in old_var.categories.items():
        new_var.categories[translate_category(cat)] = date

    # collect all the dates we have for first category assignment - this must follow the merge above,
    # or every re-found category would contribute today's date
    evidence_dates = list(new_var.categories.values())

    # set the provisional first-tagged date based on categories or the date this variant became green
    # date of becoming green, implying previous amber/red rating during a Talos run, is preserved
    if old_var.newly_green_date:
        # preserve the date this became green
        new_var.newly_green_date = old_var.newly_green_date
        evidence_dates.append(old_var.newly_green_date)

        # pick the latter of (first categorised) | (newly green but previously seen)
        new_var.first_tagged = max(min(new_var.categories.values()), old_var.newly_green_date)

    else:
        new_var.first_tagged = min(new_var.categories.values())

    # record a ClinVar star update, but don't update the dates on this basis
    # we already record 0-star as a distinct category from 1+ star
    if new_var.clinvar_stars:
        new_var.clinvar_increase = bool(
            old_var.clinvar_stars is None or new_var.clinvar_stars > old_var.clinvar_stars,
        )

    # if the latest event has an upgraded panel confidence, today's date drives the discovery date.
    # we always want to recognise a jump to green, Amber/Red panel usage depends on local appetite

    # this is a placeholder applied during liftover, we replace this value with the current confidence level
    if old_var.max_confidence == -1:
        pass

    elif (new_var.max_confidence > old_var.max_confidence) and (new_var.max_confidence >= GREEN_CONFIDENCE):
        # if the gene rating bump means this gene is now Green, bump confidence
        new_var.confidence_increase = True
        evidence_dates.append(get_granular_date())

        # the first time a panel is rated Green - first tagged is moved up
        new_var.first_tagged = get_granular_date()

        new_var.newly_green_date = get_granular_date()

    # take the highest confidence when building the history
    # outside chance a gene going green->amber would be presented as Green due to this...
    new_var.max_confidence = max(old_var.max_confidence, new_var.max_confidence)

    # we previously had a phenotype match date, carry it forward
    if old_pheno := old_var.date_of_phenotype_match:
        new_var.date_of_phenotype_match = old_pheno
        evidence_dates.append(old_pheno)

    new_var.evidence_last_updated = max(evidence_dates)


def generate_summary_stats(result_set: ResultData):
    """Reads over the variants present in the result set, and generates some per-sample and per-cohort stats."""

    # make this naive, i.e. not configured specifically based on a list of Categories in configuration
    category_count: dict[str, list[int]] = defaultdict(list)
    samples_with_no_variants: list[str] = []

    for sample_id, sample_results in result_set.results.items():
        if len(sample_results.variants) == 0:
            samples_with_no_variants.append(sample_id)
            continue

        sample_variants: dict[str, set[str]] = defaultdict(set)

        # iterate over all identified variants
        for each_var in sample_results.variants:
            # don't count variants passed-through in the history
            if not each_var.found_in_current_run:
                continue

            var_string = each_var.var_data.coordinates.string_format

            # catch all comp-het pairs as a single variant - we are electing to count comp-het events as a single
            # variant, so we have to adjust our counting for this
            # do this by identifying all sorted pairwise combinations, sorting them, creating a single String for each,
            # and counting each unique String once
            if sups := each_var.support_vars:
                var_strings = [' '.join(sorted(combo)) for combo in combinations([var_string, *sups], 2)]

            # if the variant is dominant or Hom, count it once - list of length 1
            else:
                var_strings = [var_string]

            for unique_var in var_strings:
                # populate the 'any's
                sample_variants['any'].add(unique_var)

                # find all categories associated with this variant. For each category, add to corresponding list and set
                for category_value in each_var.categories:
                    sample_variants[category_value].add(unique_var)

        # record that these were the variants seen for this sample,
        for key, set_of_strings in sample_variants.items():
            category_count[key].append(len(set_of_strings))

    # update the counts-per-sample dictionary
    number_of_samples = len(result_set.results)

    stats_count: dict[str, dict[str, int | float]] = {}
    for category_type, count_list in category_count.items():
        # pad the observed counts to the number of samples under consideration
        count_list.extend([0] * (number_of_samples - len(count_list)))

        stats_count[category_type] = {
            'total': sum(count_list),
            'mean': sum(count_list) / number_of_samples,
            'min': min(count_list),
            'max': max(count_list),
            'median': statistics.median(count_list),
            'mode': statistics.mode(count_list) if len(count_list) > 0 else 0,
            'stddev': statistics.stdev(count_list) if len(count_list) > 1 else 0.0,
        }

    result_set.metadata.variant_breakdown = stats_count

    # record samples with no variants (by sample ID)
    result_set.metadata.samples_with_no_variants = samples_with_no_variants

    # Compute unused external labels, if an external labels file is configured
    unused_ext_labels: list[dict[str, Any]] = []
    labels_path = config_retrieve(['CreateTalosHTML', 'external_labels'], None)
    if labels_path:
        ext_label_map: dict[str, dict[str, list[str]]] = read_json_from_path(labels_path, default={}) or {}

        # Remove any labels that correspond to observed variants
        for sample_id, sample_results in result_set.results.items():
            if sample_id not in ext_label_map:
                continue
            for variant in sample_results.variants:
                var_string = variant.var_data.coordinates.string_format
                ext_label_map[sample_id].pop(var_string, None)

        # Whatever remains in ext_label_map did not match any observed variants
        for sam, var_dict in ext_label_map.items():
            for var_id, labels in var_dict.items():
                unused_ext_labels.append({'sample': sam, 'variant': var_id, 'labels': labels})

    result_set.metadata.unused_ext_labels = unused_ext_labels


def get_symbol_to_ensg_mapping(panelapp: PanelApp | DownloadedPanelApp) -> dict[str, str]:
    """
    Use the PanelApp data to generate a symbol mapping.

    hail is imported inside the as_hail branch, not at module scope - it is an optional extra now,
    and every streaming consumer of this module calls this with as_hail=False.
    """
    return {gene.symbol: ensg for ensg, gene in panelapp.genes.items()}
