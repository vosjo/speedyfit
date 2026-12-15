#!/usr/bin/env python
"""
Add the Gaia DR4 pass bands (GAIA4.G, GAIA4.BP, GAIA4.RP) to the existing integrated model grids.

Only the three new columns are computed. All other columns of the integrated grids are kept as they are. Each
integrated grid is copied to <file>.backup before it is updated.

The script is installed with speedyfit, so it can be run as a command (add_gaia4_to_grids.py), or with
python scripts/add_gaia4_to_grids.py from the repository.

Usage:
    # first verify that the method reproduces an existing band (writes nothing):
    add_gaia4_to_grids.py --check

    # then add the GAIA4 bands to all grids in grid_description.yaml:
    add_gaia4_to_grids.py

    # or only some grids, from a given directory:
    add_gaia4_to_grids.py --grids kurucz munari --directory /path/to/grids

The grid directory defaults to the SPEEDYFIT_MODELS environment variable.
"""
import argparse
import os

import yaml

from speedyfit.integrate_grid import add_bands_to_integrated_grid

GAIA4_BANDS = ['GAIA4.G', 'GAIA4.BP', 'GAIA4.RP']
INTEGRATED_SUFFIX = '_lawfitzpatrick2004_Rv3.10'


def grid_files(directory, gridname, description):
    filename = description[gridname]['filename']
    raw_file = os.path.join(directory, filename + '.fits')
    integrated_file = os.path.join(directory, 'i' + filename + INTEGRATED_SUFFIX + '.fits')
    return integrated_file, raw_file


def main():
    parser = argparse.ArgumentParser(description="Add the Gaia DR4 pass bands to the integrated model grids.")
    parser.add_argument('--directory', default=os.environ.get('SPEEDYFIT_MODELS'),
                        help='Directory with the grids and grid_description.yaml (default: $SPEEDYFIT_MODELS)')
    parser.add_argument('--grids', nargs='+', default=None,
                        help='Grid names from grid_description.yaml (default: all)')
    parser.add_argument('--check', action='store_true',
                        help='Only verify the method: recompute GAIA3E.G for 20 random rows of each grid and compare '
                             'with the stored values. Nothing is written.')
    parser.add_argument('--overwrite-bands', action='store_true',
                        help='Recompute the GAIA4 bands if they are already in a grid')
    args = parser.parse_args()

    if args.directory is None:
        parser.error("Give --directory or set the SPEEDYFIT_MODELS environment variable.")

    with open(os.path.join(args.directory, 'grid_description.yaml')) as ifile:
        description = yaml.safe_load(ifile)

    gridnames = args.grids or list(description.keys())

    done = set()
    for gridname in gridnames:
        if gridname not in description:
            print(f"Unknown grid {gridname}, skipped.")
            continue

        integrated_file, raw_file = grid_files(args.directory, gridname, description)

        # several grid names can point to the same files (kurucz and kurucz2)
        if integrated_file in done:
            continue
        done.add(integrated_file)

        missing = [f for f in (integrated_file, raw_file) if not os.path.isfile(f)]
        if missing:
            print(f"{gridname}: file(s) not found, skipped: {', '.join(missing)}")
            continue

        print(f"\n=== {gridname} ===")
        if args.check:
            add_bands_to_integrated_grid(integrated_file, raw_file, GAIA4_BANDS, check_band='GAIA3E.G')
        else:
            add_bands_to_integrated_grid(integrated_file, raw_file, GAIA4_BANDS,
                                         overwrite_bands=args.overwrite_bands)


if __name__ == '__main__':
    main()
