"""
This is a placeholder, completely base class to prevent circular imports
"""

import zoneinfo
from datetime import datetime
from functools import cache

from talos.config import ConfigError, config_retrieve


@cache
def get_granular_date():
    """Cached getter/setter, delivers a YY-MM-DD String."""
    # allow users to set specific timezones
    try:
        tz = zoneinfo.ZoneInfo(config_retrieve('timezone', 'Australia/Brisbane'))
    except (ConfigError, zoneinfo.ZoneInfoNotFoundError) as zie:
        raise ConfigError(f'Invalid timezone: {zie}') from zie
    return datetime.now(tz=tz).strftime('%Y-%m-%d')
