"""Various conveniences.

Higher-level libraries like Skyfield that use this one usually have
their own date and time handling.  But for folks using this library by
itself, native Python datetime handling could be convenient.

"""
import datetime as dt
from .functions import days2mdhms, jday

class _UTC(dt.tzinfo):
    'UTC'
    zero = dt.timedelta(0)
    def __repr__(self):
        return 'UTC'
    def dst(self, datetime):
        return self.zero
    def tzname(self, datetime):
        return 'UTC'
    def utcoffset(self, datetime):
        return self.zero

UTC = _UTC()

def jday_datetime(datetime):
    """Return two floats that, when added, produce the specified Julian date.

    The first float returned gives the date, while the second float
    provides an additional offset for the particular hour, minute, and
    second of that date.  Because the second float is much smaller in
    magnitude it can, unlike the first float, be accurate down to very
    small fractions of a second.

    >>> jd, fr = jday(2020, 2, 11, 13, 57, 0)
    >>> jd
    2458890.5
    >>> fr
    0.58125

    Note that the first float, which gives the moment of midnight that
    commences the given calendar date, always carries the fraction
    ``.5`` because Julian dates begin and end at noon.  This made Julian
    dates more convenient for astronomers in Europe, by making the whole
    night belong to a single Julian date.

    The input is a native `datetime` object. Timezone of the input is
    converted internally to UTC.

    """
    u = datetime.astimezone(UTC)
    year = u.year
    mon = u.month
    day = u.day
    hr = u.hour
    minute = u.minute
    sec = u.second + u.microsecond * 1e-6

    return jday(year, mon, day, hr, minute, sec)

def sat_epoch_datetime(sat):
    """Return the epoch of the given satellite as a Python datetime."""
    # Get Julian date components from satellite
    jd = sat.jdsatepoch
    fr = sat.jdsatepochf
    
    # Convert Julian date to calendar date components
    mon, day, hr, minute, sec = days2mdhms(jd + fr)
    year = int(jd - 1721425.5) // 365.25 + 1  # Approximate year calculation
    
    # More precise year calculation
    # Julian day 1721425.5 corresponds to year 0, but we need to be more precise
    temp_jd = jd + fr - 0.5  # Adjust to midnight
    a = int(temp_jd + 0.5) + 1537
    if a >= 2299161:
        alpha = int((a - 1867216.25) / 36524.25)
        a = a + 1 + alpha - int(alpha / 4)
    
    b = a + 1524
    c = int((b - 122.1) / 365.25)
    d = int(365.25 * c)
    e = int((b - d) / 30.6001)
    
    year = c - 4716
    if e <= 13:
        mon = e - 1
    else:
        mon = e - 13
        year = year + 1
    
    # Create datetime object
    microsecond = int((sec % 1) * 1e6)
    sec = int(sec)
    
    return dt.datetime(year, mon, day, hr, minute, sec, microsecond, UTC)
