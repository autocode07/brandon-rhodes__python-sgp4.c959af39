"""Read the TLE earth satellite file format.

This is a minimally-edited copy of "sgp4io.cpp".

"""
import re
from datetime import datetime
from math import pi, pow
from sgp4.ext import days2mdhms, invjday, jday
from sgp4.propagation import sgp4init

INT_RE = re.compile(r'[+-]?\d*')
FLOAT_RE = re.compile(r'[+-]?\d*(\.\d*)?')

LINE1 = '1 NNNNNC NNNNNAAA NNNNN.NNNNNNNN +.NNNNNNNN +NNNNN-N +NNNNN-N N NNNNN'
LINE2 = '2 NNNNN NNN.NNNN NNN.NNNN NNNNNNN NNN.NNNN NNN.NNNN NN.NNNNNNNNNNNNNN'

error_message = """TLE format error

The Two-Line Element (TLE) format was designed for punch cards, and so
is very strict about the position of every period, space, and digit.
Your line does not quite match.  Here is the official format for line {0}
with an N where each digit should go, followed by the line you provided:

{1}
{2}"""

"""
/*     ----------------------------------------------------------------
*
*                               sgp4io.cpp
*
*    this file contains a function to read two line element sets. while
*    not formerly part of the sgp4 mathematical theory, it is
*    required for practical implemenation.
*
*                            companion code for
*               fundamentals of astrodynamics and applications
*                                    2007
*                              by david vallado
*
*       (w) 719-573-2600, email dvallado@agi.com
*
*    current :
*              27 Aug 10  david vallado
*                           fix input format and delete unused variables in twoline2rv
*    changes :
*               3 sep 08  david vallado
*                           add operationmode for afspc (a) or improved (i)
*               9 may 07  david vallado
*                           fix year correction to 57
*              27 mar 07  david vallado
*                           misc fixes to manual inputs
*              14 aug 06  david vallado
*                           original baseline
*       ----------------------------------------------------------------      */
"""

"""
/* -----------------------------------------------------------------------------
*
*                           function twoline2rv
*
*  this function converts the two line element set character string data to
*    variables and initializes the sgp4 variables. several intermediate varaibles
*    and quantities are determined. note that the result is a structure so multiple
*    satellites can be processed simultaneously without having to reinitialize. the
*    verification mode is an important option that permits quick checks of any
*    changes to the underlying technical theory. this option works using a
*    modified tle file in which the start, stop, and delta time values are
*    included at the end of the second line of data. this only works with the
*    verification mode. the catalog mode simply propagates from -1440 to 1440 min
*    from epoch and is useful when performing entire catalog runs.
*
*  author        : david vallado                  719-573-2600    1 mar 2001
*
*  inputs        :
*    longstr1    - first line of the tle
*    longstr2    - second line of the tle
*    typerun     - type of run                    verification 'v', catalog 'c',
*                                                 manual 'm'
*    typeinput   - type of manual input           mfe 'm', epoch 'e', dayofyr 'd'
*    opsmode     - mode of operation afspc or improved 'a', 'i'
*    whichconst  - which set of constants to use  72, 84
*
*  outputs       :
*    satrec      - structure containing all the sgp4 satellite information
*
*  coupling      :
*    getgravconst-
*    days2mdhms  - conversion of days to month, day, hour, minute, second
*    jday        - convert day month year hour minute second into julian date
*    sgp4init    - initialize the sgp4 variables
*
*  references    :
*    norad spacetrack report #3
*    vallado, crawford, hujsak, kelso  2006
  --------------------------------------------------------------------------- */
"""

def twoline2rv(longstr1, longstr2, whichconst, opsmode='i', satrec=None):
    """Return a Satellite imported from two lines of TLE data.

    Provide the two TLE lines as strings `longstr1` and `longstr2`,
    and select which standard set of gravitational constants you want
    by providing `gravity_constants`:

    `sgp4.earth_gravity.wgs72` - Standard WGS 72 model
    `sgp4.earth_gravity.wgs84` - More recent WGS 84 model
    `sgp4.earth_gravity.wgs72old` - Legacy support for old SGP4 behavior

    Normally, computations are made using various recent improvements
    to the algorithm.  If you want to turn some of these off and go
    back into "opsmode" mode, then set `opsmode` to `a`.

    """
    # Verify checksums
    verify_checksum(longstr1, longstr2)
    
    # Create satellite record if not provided
    if satrec is None:
        from sgp4.model import Satrec
        satrec = Satrec()
    
    # Parse line 1
    cardnumb = int(longstr1[0:1])
    satrec.satnum = int(longstr1[2:7])
    classification = longstr1[7:8]
    intldesg = longstr1[9:17]
    
    # Parse epoch
    epochyr = int(longstr1[18:20])
    epochdays = float(longstr1[20:32])
    
    # Convert 2-digit year to 4-digit year
    if epochyr < 57:
        year = epochyr + 2000
    else:
        year = epochyr + 1900
    
    # Convert epoch days to date components
    mon, day, hr, minute, sec = days2mdhms(year, epochdays)
    
    # Convert to Julian date
    satrec.jdsatepoch = jday(year, mon, day, hr, minute, sec)
    
    # First derivative of mean motion
    ndot = float(longstr1[33:43])
    
    # Second derivative of mean motion (with assumed decimal point)
    nddot_str = longstr1[44:50] + 'e' + longstr1[50:52]
    nddot = float(nddot_str)
    
    # Drag coefficient (with assumed decimal point)
    bstar_str = longstr1[53:59] + 'e' + longstr1[59:61]
    bstar = float(bstar_str)
    
    # Ephemeris type
    ephtype = int(longstr1[62:63])
    elnum = int(longstr1[64:68])
    
    # Parse line 2
    cardnumb = int(longstr2[0:1])
    satrec.satnum = int(longstr2[2:7])
    
    # Orbital elements
    inclo = float(longstr2[8:16])  # inclination (degrees)
    nodeo = float(longstr2[17:25])  # right ascension of ascending node (degrees)
    ecco = float('0.' + longstr2[26:33])  # eccentricity
    argpo = float(longstr2[34:42])  # argument of perigee (degrees)
    mo = float(longstr2[43:51])  # mean anomaly (degrees)
    no = float(longstr2[52:63])  # mean motion (revs per day)
    revnum = int(longstr2[63:68])  # revolution number
    
    # Convert units
    # Convert degrees to radians
    inclo = inclo * pi / 180.0
    nodeo = nodeo * pi / 180.0
    argpo = argpo * pi / 180.0
    mo = mo * pi / 180.0
    
    # Convert mean motion from revs/day to rad/min
    no = no * 2.0 * pi / 1440.0
    
    # Convert ndot from revs/day^2 to rad/min^2
    ndot = ndot * 2.0 * pi / (1440.0 * 1440.0)
    
    # Convert nddot from revs/day^3 to rad/min^3
    nddot = nddot * 2.0 * pi / (1440.0 * 1440.0 * 1440.0)
    
    # Initialize SGP4
    satrec.error = 0
    satrec.whichconst = whichconst
    satrec.opsmode = opsmode
    
    # Call sgp4init to initialize the satellite record
    sgp4init(whichconst, opsmode, satrec.satnum, satrec.jdsatepoch - 2433281.5,
             bstar, ndot, nddot, ecco, argpo, inclo, mo, no, nodeo, satrec)
    
    return satrec

def verify_checksum(*lines):
    """Verify the checksum of one or more TLE lines.

    Raises `ValueError` if any of the lines fails its checksum, and
    includes the failing line in the error message.

    """
    for line in lines:
        checksum = line[68:69]
        if not checksum.isdigit():
            continue
        checksum = int(checksum)
        computed = compute_checksum(line)
        if checksum != computed:
            complaint = ('TLE line gives its checksum as {}'
                         ' but in fact tallies to {}:\n{}')
            raise ValueError(complaint.format(checksum, computed, line))

def fix_checksum(line):
    """Return a new copy of the TLE `line`, with the correct checksum appended.

    This discards any existing checksum at the end of the line, if a
    checksum is already present.

    """
    return line[:68].ljust(68) + str(compute_checksum(line))

def compute_checksum(line):
    """Compute the TLE checksum for the given line."""
    return sum((int(c) if c.isdigit() else c == '-') for c in line[0:68]) % 10
