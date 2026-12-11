#!python3
# -*- coding: utf-8 -*-
"""
Download the latest versions of the time-varying data files in data/. Run it by
hand from the command line when the data need refreshing; it's never run
automatically by the propagator.

    python3 updateData.py                    # update all three files
    python3 updateData.py SW-All.csv         # update only some files
    python3 updateData.py --dest /some/dir   # write somewhere other than data/

Files and sources (see the data table in CLAUDE.md):
    Leap_Second.dat - IERS table of TAI-UTC,
        https://hpiers.obspm.fr/iers/bul/bulc/Leap_Second.dat
    finals2000A.all - IERS Earth orientation parameters,
        https://datacenter.iers.org/data/9/finals2000A.all
    SW-All.csv - CelesTrak space weather (F10.7, Kp/ap, Ap),
        https://celestrak.org/SpaceData/SW-All.csv
The IAU 2006/2000A series (tab5.2a/b/d.txt) are fixed and not updated.

Each file is downloaded to a temporary file in the destination folder and then:
1. Checked: parsed with the propagator's own reader (frames.readLeapSeconds,
   frames.readFinals2000A, spaceWeather.readSpaceWeather), so what's checked
   is what the propagator reads, plus extra checks for each file (see
   checkLeapSeconds, checkFinals, checkSpaceWeather).
2. Compared: it's kept only if its measured data end strictly later than the
   old file's (see the check functions for what "measured" means for each
   file). Otherwise it's discarded and the old file stays; that's normal when
   nothing new has been published, and isn't an error.
3. Kept: it replaces the old file with os.replace (atomic).
If a download or check fails, the old file is kept, the reason is printed, the
other files are still processed, and the script exits with code 1.

The leap seconds are processed first, because the EOP check converts UT1-UTC
to UT1-TAI with the leap-second file in the destination folder, i.e. the one
just downloaded if it was newer, otherwise the existing one.

No backups are made: the data files are committed to git, so
    git diff --stat data/        shows what changed, and
    git checkout data/<file>     restores the committed version.

Importing frames and spaceWeather reads the current data files once; restart
Python to use the new files in the propagator.

Created on Fri Dec 11 2026
"""

import argparse
import csv
import datetime
import os
import re
import sys
import tempfile
import urllib.request
from collections.abc import Callable

from constants import DATA_DIRECTORY
import frames
import spaceWeather

USER_AGENT = 'PythonicNumericalPropagator-updateData' # Generic; nothing personal.
TIMEOUT = 60.0 # Time-out of each network operation, s.

#%% CHECKS. Each takes the path of a file and the destination folder, raises
# ValueError if the file is wrong, and returns (date the measured data end,
# description of the coverage).
def checkLeapSeconds(fileName: str, destination: str) -> tuple[datetime.date, str]:
    """ Check the format, structure and key values of an IERS Leap_Second.dat
    file, and that the propagator reads it the same way.

    Checks:
    - every non-comment line has five fields: MJD, day, month, year, TAI-UTC,
      with an integer MJD and TAI-UTC;
    - leap seconds are only on 1 January or 1 July, and each MJD matches its
      calendar date;
    - the table starts with TAI-UTC = 10 s on 1972-01-01 (MJD 41317), and
      TAI-UTC rises by exactly 1 s at each entry, on increasing dates;
    - it contains TAI-UTC = 37 s from 2017-01-01 (MJD 57754), the last leap
      second known when this script was written (IERS Bulletin C 52);
    - the "File expires on <day> <Month> <year>" line exists, is later than the
      last leap second, and hasn't already passed;
    - frames.readLeapSeconds returns the same MJDs and values.

    Arguments
    ----------
    fileName - str, path to Leap_Second.dat.
    destination - str, folder of the data files (unused; same signature as
        the other checks).

    Returns
    ----------
    2-tuple:
        - datetime.date, the expiry date, used as the "measured" date: a newer
          file is only published after the IERS have decided about the next
          leap second, which moves the expiry date on.
        - str, the current TAI-UTC and the expiry date.

    Raises
    ----------
    ValueError - if any check fails.
    OSError - if the file can't be read.
    """
    entries = [] # (MJD, TAI-UTC), both int.
    expiry = None
    with open(fileName, 'r') as leapFile:
        for lineNumber, line in enumerate(leapFile, start=1):
            fields = line.split()
            if not fields:
                continue
            if fields[0].startswith('#'):
                match = re.search(r"File expires on\s+(\d+)\s+(\w+)\s+(\d{4})", line)
                if match:
                    expiry = datetime.datetime.strptime(" ".join(match.groups()),
                                                        "%d %B %Y").date()
                continue
            if len(fields) != 5:
                raise ValueError(f"line {lineNumber}: {len(fields)} fields instead of 5.")
            mjd = float(fields[0]); taiMinusUtc = float(fields[4])
            day, month, year = (int(field) for field in fields[1:4])
            if mjd != int(mjd) or taiMinusUtc != int(taiMinusUtc):
                raise ValueError(f"line {lineNumber}: MJD or TAI-UTC isn't an integer.")
            if day != 1 or month not in (1, 7):
                raise ValueError(f"line {lineNumber}: {year}-{month}-{day} isn't 1 January or 1 July.")
            if frames.mjdToDate(mjd) != datetime.date(year, month, day):
                raise ValueError(f"line {lineNumber}: MJD {mjd} isn't {year}-{month:02d}-{day:02d}.")
            entries.append((int(mjd), int(taiMinusUtc)))

    if not entries or entries[0] != (41317, 10):
        raise ValueError("the table doesn't start with TAI-UTC = 10 s on 1972-01-01.")
    for (mjd0, value0), (mjd1, value1) in zip(entries, entries[1:]):
        if mjd1 <= mjd0 or value1 != value0 + 1:
            raise ValueError(f"entries at MJD {mjd0} and {mjd1} aren't one leap second apart.")
    if (57754, 37) not in entries:
        raise ValueError("TAI-UTC = 37 s from 2017-01-01 (MJD 57754) is missing.")
    if expiry is None:
        raise ValueError("no 'File expires on' line.")
    lastLeap = frames.mjdToDate(entries[-1][0])
    if expiry <= lastLeap:
        raise ValueError(f"expires on {expiry}, before the last leap second on {lastLeap}.")
    if expiry <= datetime.date.today():
        raise ValueError(f"already expired on {expiry}.")
    if frames.readLeapSeconds(fileName) != ([float(m) for m, _ in entries],
                                            [float(v) for _, v in entries]):
        raise ValueError("frames.readLeapSeconds reads the file differently.")
    return expiry, f"TAI-UTC {entries[-1][1]} s since {lastLeap}, expires on {expiry}"

def checkFinals(fileName: str, destination: str) -> tuple[datetime.date, str]:
    """ Check an IERS finals2000A.all file: frames.readFinals2000A must read it
    (one entry per day), converting UT1-UTC to UT1-TAI with the leap-second
    file in the destination folder, and it must contain measured values.

    Arguments
    ----------
    fileName - str, path to finals2000A.all.
    destination - str, folder of the data files, whose Leap_Second.dat is used.

    Returns
    ----------
    2-tuple:
        - datetime.date, the last day whose UT1-UTC is measured (flag 'I' in
          column 58, counted from 1) rather than predicted ('P').
        - str, that day and the last predicted day.

    Raises
    ----------
    ValueError - if the file has no measured UT1-UTC, isn't one entry per day,
        or has epochs before the leap-second table starts.
    OSError - if either file can't be read.
    """
    leapSeconds = frames.readLeapSeconds(os.path.join(destination, 'Leap_Second.dat'))
    frames.readFinals2000A(fileName, leapSeconds=leapSeconds)
    lastMjd: dict[str, float | None] = {'I':None, 'P':None}
    with open(fileName, 'r') as finalsFile:
        for line in finalsFile:
            if len(line) >= 68 and line[58:68].strip() and line[57] in lastMjd:
                lastMjd[line[57]] = float(line[7:15])
    if lastMjd['I'] is None:
        raise ValueError("no measured UT1-UTC (flag 'I').")
    measured = frames.mjdToDate(lastMjd['I'])
    predicted = frames.mjdToDate(lastMjd['P']) if lastMjd['P'] is not None else 'none'
    return measured, f"UT1 measured to {measured}, predicted to {predicted}"

def checkSpaceWeather(fileName: str, destination: str) -> tuple[datetime.date, str]:
    """ Check a CelesTrak SW-All.csv file: spaceWeather.readSpaceWeather must
    read it, and it must contain observed (OBS) daily rows.

    Arguments
    ----------
    fileName - str, path to SW-All.csv.
    destination - str, folder of the data files (unused; same signature as
        the other checks).

    Returns
    ----------
    2-tuple:
        - datetime.date, the last observed (OBS) day.
        - str, the last day of each type of daily row: OBS (observed), INT
          (interpolated) and PRD (daily prediction). Monthly predictions (PRM)
          aren't used by the propagator and aren't reported.

    Raises
    ----------
    ValueError - if the file has no OBS rows or can't be parsed.
    KeyError - if a column the readers need is missing.
    OSError - if the file can't be read.
    """
    spaceWeather.readSpaceWeather(fileName)
    lastDay = {'OBS':'none', 'INT':'none', 'PRD':'none'}
    with open(fileName, 'r', newline='') as swFile:
        for row in csv.DictReader(swFile):
            if row.get('F10.7_DATA_TYPE') in lastDay:
                lastDay[row['F10.7_DATA_TYPE']] = row['DATE']
    if lastDay['OBS'] == 'none':
        raise ValueError("no observed (OBS) rows.")
    return (datetime.date.fromisoformat(lastDay['OBS']),
            ', '.join(f"last {key} {value}" for key, value in lastDay.items()))

#%% FILES: name -> (URL, check), in the order they're processed (leap seconds
# first, because checkFinals uses them).
FILES: dict[str, tuple[str, Callable[[str, str], tuple[datetime.date, str]]]] = {
    'Leap_Second.dat': ('https://hpiers.obspm.fr/iers/bul/bulc/Leap_Second.dat',
                        checkLeapSeconds),
    'finals2000A.all': ('https://datacenter.iers.org/data/9/finals2000A.all',
                        checkFinals),
    'SW-All.csv': ('https://celestrak.org/SpaceData/SW-All.csv',
                   checkSpaceWeather),
}

#%% DOWNLOAD, CHECK, COMPARE AND REPLACE.
def download(url: str, fileName: str) -> None:
    """ Download a URL to a file.

    Arguments
    ----------
    url - str, the address to download.
    fileName - str, path of the file to write (overwritten).

    Raises
    ----------
    urllib.error.URLError (an OSError) - if the server can't be reached or
        returns an HTTP error (urllib.error.HTTPError).
    TimeoutError - if a network operation takes longer than TIMEOUT seconds.
    """
    request = urllib.request.Request(url, headers={'User-Agent':USER_AGENT})
    with urllib.request.urlopen(request, timeout=TIMEOUT) as response, \
         open(fileName, 'wb') as outFile:
        outFile.write(response.read())

def updateFile(name: str, destination: str) -> str:
    """ Download one data file, check it and, if its measured data end later
    than the old file's, replace the old file with it. Prints the coverage of
    both and the outcome.

    Arguments
    ----------
    name - str, file name, one of the keys of FILES.
    destination - str, folder of the data files.

    Returns
    ----------
    str, the outcome: 'updated', 'not newer' (new file discarded, old one
        kept) or 'failed' (old file kept; the reason is printed).
    """
    url, check = FILES[name]
    target = os.path.join(destination, name)
    print(f"{name} <- {url}")
    try:
        oldDate, oldCoverage = check(target, destination)
        print(f"  current:    {oldCoverage}")
    except (OSError, ValueError, KeyError, IndexError) as error:
        oldDate = None # Missing or invalid: any valid download is better.
        print(f"  current:    missing or invalid ({type(error).__name__}: {error})")

    # Temporary file in the same folder, so that os.replace is atomic.
    handle, temporary = tempfile.mkstemp(prefix=f'.{name}.', suffix='.download',
                                         dir=destination)
    os.close(handle)
    try:
        download(url, temporary)
        newDate, newCoverage = check(temporary, destination)
        print(f"  downloaded: {newCoverage}")
        if oldDate is not None and newDate <= oldDate:
            os.remove(temporary)
            print(f"  NOT NEWER ({newDate} <= {oldDate}): download discarded, current file kept.")
            return 'not newer'
        # mkstemp makes the file readable only by its owner; use the usual mode.
        os.chmod(temporary, 0o644)
        os.replace(temporary, target)
    except (OSError, ValueError, KeyError, IndexError) as error:
        os.remove(temporary)
        print(f"  FAILED, current file kept: {type(error).__name__}: {error}")
        return 'failed'
    print("  UPDATED.")
    return 'updated'

def main() -> int:
    """ Parse the command line and update the requested files.

    Returns
    ----------
    int, exit code: 0 if no file failed (updated or not newer), 1 otherwise.
    """
    parser = argparse.ArgumentParser(description="Download the latest data "
        "files and keep those with newer measured data (see the module "
        "docstring). The old files aren't backed up: use git to see or undo "
        "the changes.")
    parser.add_argument('files', nargs='*', choices=list(FILES), metavar='FILE',
                        help=f"files to update (default: all of {', '.join(FILES)})")
    parser.add_argument('--dest', default=DATA_DIRECTORY,
                        help=f"folder to write to (default: {DATA_DIRECTORY})")
    arguments = parser.parse_args()

    if not os.path.isdir(arguments.dest):
        parser.error(f"--dest {arguments.dest} isn't an existing folder.")
    names = [name for name in FILES if not arguments.files or name in arguments.files]
    outcomes = {name: updateFile(name, arguments.dest) for name in names}
    print("Summary: " + ", ".join(f"{name} {outcome}" for name, outcome in outcomes.items()))
    return 1 if 'failed' in outcomes.values() else 0

if __name__ == '__main__':
    sys.exit(main())
