# -*- coding: utf-8 -*-
"""
Space weather indices for the NRLMSISE-00 atmospheric model, looked up at the
propagation epoch from the CelesTrak space weather file, so that solar and
geomagnetic activity change during the propagation instead of being fixed.

Data file (in data/, committed to the repository):
    SW-All.csv - daily geomagnetic indices (3-hourly Kp and ap, daily Ap) and
        F10.7 solar radio flux. Source: https://celestrak.org/SpaceData/SW-All.csv
        Format: https://celestrak.org/SpaceData/SpaceWx-format.php
        The F10.7_DATA_TYPE column says what each row is:
            OBS - observed,
            INT - interpolated (missing observations),
            PRD - daily predictions (about 45 days after the download),
            PRM - monthly predictions (years ahead; F10.7 only, no ap).
        Only the daily rows (OBS, INT, PRD) are used, because NRLMSISE-00 needs
        the 3-hourly ap history. Re-download the file to extend the daily
        predictions, or to replace predictions with observations.

NRLMSISE-00 inputs (see nrlmsise_00_header.py, NRLMSISE-00 documentation):
    f107  - OBSERVED (not adjusted to 1 AU) F10.7 of the PREVIOUS day,
    f107A - 81-day average of observed F10.7, centred on the day,
    ap    - daily Ap,
    ap_a  - 7 values: daily Ap; 3-hourly ap at the current time and 3, 6 and
            9 hours before; the averages of the eight 3-hourly ap from 12 to
            33 hours before and from 36 to 57 hours before. Used by the model
            only if flags.switches[9] == -1.

Created on Fri Dec 11 2026
"""

import csv
import os

from constants import (DATA_DIRECTORY, MJD_EPOCH, SECONDS_PER_AP_INTERVAL,
                       AP_INTERVALS_PER_DAY)
import frames

def readSpaceWeather(fileName=os.path.join(DATA_DIRECTORY, 'SW-All.csv')):
    """ Read the daily rows (observed, interpolated and daily predicted) of the
    CelesTrak space weather file.

    Arguments
    ----------
    fileName - str, path to SW-All.csv.

    Returns
    ----------
    dict with keys:
        'firstMjd' - int, UTC Modified Julian Date of the first day, in days,
        'F10.7' - list of floats, observed F10.7 of each day, in solar flux
            units (1 sfu = 1e-22 W m^-2 Hz^-1),
        'F10.7A' - list of floats, 81-day average of the observed F10.7
            centred on each day, in sfu,
        'Ap' - list of floats, daily Ap of each day (in units of 2 nT),
        'ap' - list of floats, the 3-hourly ap of all the days in one list
            (8 per day, from 00-03 UT to 21-24 UT), in units of 2 nT.
        Element i of the daily lists is the day firstMjd + i.

    Raises
    ----------
    ValueError - if the daily rows aren't consecutive days.
    """
    mjds = []; f107 = []; f107A = []; dailyAp = []; threeHourlyAp = []
    with open(fileName, 'r', newline='') as swFile:
        for row in csv.DictReader(swFile):
            if row['F10.7_DATA_TYPE'] not in ('OBS', 'INT', 'PRD'):
                continue # Monthly predictions (PRM) have no ap.
            year, month, day = (int(x) for x in row['DATE'].split('-'))
            mjds.append( (MJD_EPOCH.replace(year=year, month=month, day=day) - MJD_EPOCH).days )
            f107.append( float(row['F10.7_OBS']) )
            f107A.append( float(row['F10.7_OBS_CENTER81']) )
            dailyAp.append( float(row['AP_AVG']) )
            threeHourlyAp.extend( float(row[f'AP{k}']) for k in range(1, AP_INTERVALS_PER_DAY+1) )

    # getSpaceWeather relies on exactly one row per day.
    if any(b - a != 1 for a, b in zip(mjds, mjds[1:])):
        raise ValueError(f"The daily rows of {fileName} aren't consecutive days.")
    return {'firstMjd':mjds[0], 'F10.7':f107, 'F10.7A':f107A, 'Ap':dailyAp,
            'ap':threeHourlyAp}

SPACE_WEATHER = readSpaceWeather() # Read once, at import.

def getSpaceWeather(epoch0Utc, elapsedSecs):
    """ Space weather inputs for NRLMSISE-00 at elapsedSecs SI seconds after
    the UTC epoch epoch0Utc. Uses the data read from data/SW-All.csv at
    import (the module-level SPACE_WEATHER).

    Arguments
    ----------
    epoch0Utc - datetime.datetime, timezone-aware UTC epoch at elapsedSecs = 0.
    elapsedSecs - float, SI seconds since epoch0Utc.

    Returns
    ----------
    dict with keys:
        'F10.7' - float, observed F10.7 of the previous day (UTC), in sfu,
        'F10.7A' - float, 81-day average of observed F10.7 centred on the
            current day, in sfu,
        'Ap' - float, daily Ap of the current day (in units of 2 nT),
        'apArray' - list of 7 floats for nrlmsise_00_header.ap_array.a, in
            units of 2 nT: daily Ap; 3-hourly ap at the current time and 3, 6
            and 9 hours before; the average of the eight 3-hourly ap from 12 to
            33 hours before, and from 36 to 57 hours before.

    Raises
    ----------
    ValueError - if the epoch is less than 3 days after the start of the data
        (the ap history needs 57 hours) or after the last daily prediction.
        Re-download SW-All.csv to extend the predictions.
    """
    utcDay, utcSeconds = frames.getTimeScales(epoch0Utc, elapsedSecs)['UTC']
    day = utcDay - SPACE_WEATHER['firstMjd'] # Index of the current day.
    numberOfDays = len(SPACE_WEATHER['Ap'])
    if not 3 <= day < numberOfDays:
        firstMjd = SPACE_WEATHER['firstMjd']
        raise ValueError(f"MJD {utcDay} is outside the daily space weather data "
                         f"(MJD {firstMjd+3} to {firstMjd+numberOfDays-1}). "
                         "Download a newer SW-All.csv to data/.")

    # Index of the current 3-hour interval in the list of all 3-hourly ap.
    # min() because the seconds of day may be 86400 - tiny, i.e. still interval 7.
    current = day*AP_INTERVALS_PER_DAY + min(int(utcSeconds//SECONDS_PER_AP_INTERVAL),
                                             AP_INTERVALS_PER_DAY-1)
    ap = SPACE_WEATHER['ap']
    apArray = [SPACE_WEATHER['Ap'][day],
               ap[current], ap[current-1], ap[current-2], ap[current-3],
               sum(ap[current-11:current-3])/8.0,   # Intervals 12...33 h before.
               sum(ap[current-19:current-11])/8.0]  # Intervals 36...57 h before.
    return {'F10.7':SPACE_WEATHER['F10.7'][day-1], 'F10.7A':SPACE_WEATHER['F10.7A'][day],
            'Ap':SPACE_WEATHER['Ap'][day], 'apArray':apArray}
