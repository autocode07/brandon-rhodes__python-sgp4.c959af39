"""Support for the new Orbit Mean-Elements Message format for TLE data."""

import csv
import xml.etree.ElementTree as ET
from datetime import datetime
from math import pi
from sgp4.api import WGS72

def parse_csv(file):
    return csv.DictReader(file)

def parse_xml(file):
    """TODO: Implement this function"""
    tree = ET.parse(file)
    root = tree.getroot()
    
    # Find all satellite/object elements in the XML
    for elem in root.iter():
        if elem.tag.endswith('omm') or 'omm' in elem.tag.lower():
            # Extract orbital elements from the XML structure
            record = {}
            
            # Map XML element names to the expected field names
            for child in elem:
                tag = child.tag.upper()
                if tag.endswith('NORAD_CAT_ID') or tag == 'NORAD_CAT_ID':
                    record['NORAD_CAT_ID'] = child.text
                elif tag.endswith('EPOCH') or tag == 'EPOCH':
                    record['EPOCH'] = child.text
                elif tag.endswith('MEAN_MOTION') or tag == 'MEAN_MOTION':
                    record['MEAN_MOTION'] = child.text
                elif tag.endswith('ECCENTRICITY') or tag == 'ECCENTRICITY':
                    record['ECCENTRICITY'] = child.text
                elif tag.endswith('INCLINATION') or tag == 'INCLINATION':
                    record['INCLINATION'] = child.text
                elif tag.endswith('RA_OF_ASC_NODE') or tag == 'RA_OF_ASC_NODE':
                    record['RA_OF_ASC_NODE'] = child.text
                elif tag.endswith('ARG_OF_PERICENTER') or tag == 'ARG_OF_PERICENTER':
                    record['ARG_OF_PERICENTER'] = child.text
                elif tag.endswith('MEAN_ANOMALY') or tag == 'MEAN_ANOMALY':
                    record['MEAN_ANOMALY'] = child.text
                elif tag.endswith('MEAN_MOTION_DOT') or tag == 'MEAN_MOTION_DOT':
                    record['MEAN_MOTION_DOT'] = child.text
                elif tag.endswith('MEAN_MOTION_DDOT') or tag == 'MEAN_MOTION_DDOT':
                    record['MEAN_MOTION_DDOT'] = child.text
                elif tag.endswith('BSTAR') or tag == 'BSTAR':
                    record['BSTAR'] = child.text
            
            if record:  # Only yield if we found orbital element data
                yield record

_epoch0 = datetime(1949, 12, 31)
_to_radians = pi / 180.0
_ndot_units = 1036800.0 / pi  # See SGP4.cpp for details.

def initialize(sat, fields):
    epoch_datetime = datetime.strptime(fields['EPOCH'], '%Y-%m-%dT%H:%M:%S.%f')
    epoch = (epoch_datetime - _epoch0).total_seconds() / 86400.0

    argpo = float(fields['ARG_OF_PERICENTER']) * _to_radians
    bstar = float(fields['BSTAR'])
    ecco = float(fields['ECCENTRICITY'])
    inclo = float(fields['INCLINATION']) * _to_radians
    mo = float(fields['MEAN_ANOMALY']) * _to_radians
    nddot = float(fields['MEAN_MOTION_DDOT'])
    ndot = float(fields['MEAN_MOTION_DOT']) / _ndot_units
    no_kozai = float(fields['MEAN_MOTION']) / 720.0 * pi
    nodeo = float(fields['RA_OF_ASC_NODE']) * _to_radians
    satnum = int(fields['NORAD_CAT_ID'])

    sat.sgp4init(WGS72, 'i', satnum, epoch, bstar, ndot, nddot, ecco,
                 argpo, inclo, mo, no_kozai, nodeo)
