
'''
Script checks whether any file under library_path is newer than timestamp_file.
If this is the case, the ExternalProject step stamps from "configure" onwards
are removed from timestamp_path, so configure, build, install (and test) of the
external project are redone at the next make.

The other files in timestamp_path (e.g. <project>-custominfo.txt,
*-info.txt, *.cmake) are written by CMake at configure time only and must be
kept, otherwise make fails with "No rule to make target ...".
'''

import os
import sys

timestamp_file = sys.argv[1]   # <stamp_dir>/<project>-configure
timestamp_path = sys.argv[2]   # <stamp_dir>
library_path   = sys.argv[3]   # source directory of the external project

# silently exit if time stamp file does not exist
if not os.path.isfile(timestamp_file):
    sys.exit(0)

# sanity check
if os.path.dirname(timestamp_file) != timestamp_path:
    sys.exit(0)

# get time of configure stamp
stamp_time = os.path.getmtime(timestamp_file)

# find out whether any file within library_path is newer than timestamp_file
reset_stamp = False
for root, dirnames, filenames in os.walk(library_path):
    for filename in filenames:
        if os.path.getmtime(os.path.join(root, filename)) > stamp_time:
            reset_stamp = True
            break
    if reset_stamp:
        break

if reset_stamp:
    project = os.path.basename(timestamp_file)[:-len('-configure')]
    for step in ('configure', 'build', 'install', 'test', 'done'):
        stamp = os.path.join(timestamp_path, project + '-' + step)
        if os.path.isfile(stamp):
            os.remove(stamp)
