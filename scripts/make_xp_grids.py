#!/usr/bin/env python
"""
Build the Gaia DR4 XP coefficient grids for the model grids in grid_description.yaml.

For every integrated photometry grid i<grid>_law..._Rv....fits, an XP coefficient grid xp<grid>_law..._Rv....fits is
written next to it, with the same rows (teff, logg, ebv). Each row is reddened from the raw model and projected onto
the Gaia DR4 XP instrument model with gaiaxpy.simulate. The integrated and raw grids are not modified.

The script is installed with speedyfit, so it can be run as a command (make_xp_grids.py), or with
python scripts/make_xp_grids.py from the repository.

Usage:
    # all grids in grid_description.yaml:
    make_xp_grids.py

    # only some grids, from a given directory:
    make_xp_grids.py --grids kurucz tmap --directory /path/to/grids

The grid directory defaults to the SPEEDYFIT_MODELS environment variable. Existing XP grids are skipped unless
--overwrite is given.
"""
import argparse
import os

import yaml

from speedyfit.gaia.xp_grid import build_xp_grid, xp_grid_filename

INTEGRATED_SUFFIX = '_lawfitzpatrick2004_Rv3.10'


def main():
    parser = argparse.ArgumentParser(description="Build the Gaia DR4 XP coefficient grids.")
    parser.add_argument('--directory', default=os.environ.get('SPEEDYFIT_MODELS'),
                        help='Directory with the grids and grid_description.yaml (default: $SPEEDYFIT_MODELS)')
    parser.add_argument('--grids', nargs='+', default=None,
                        help='Grid names from grid_description.yaml (default: all)')
    parser.add_argument('--overwrite', action='store_true', help='Rebuild XP grids that already exist')
    parser.add_argument('--batch-size', type=int, default=500,
                        help='Number of spectra per gaiaxpy.simulate call (default: 500)')
    args = parser.parse_args()

    if args.directory is None:
        parser.error("Give --directory or set the SPEEDYFIT_MODELS environment variable.")

    with open(os.path.join(args.directory, 'grid_description.yaml')) as ifile:
        description = yaml.safe_load(ifile)

    done = set()
    for gridname in args.grids or list(description.keys()):
        if gridname not in description:
            print(f"Unknown grid {gridname}, skipped.")
            continue

        filename = description[gridname]['filename']
        raw_file = os.path.join(args.directory, filename + '.fits')
        integrated_file = os.path.join(args.directory, 'i' + filename + INTEGRATED_SUFFIX + '.fits')
        xp_file = xp_grid_filename(integrated_file)

        # several grid names can point to the same files (kurucz and kurucz2)
        if xp_file in done:
            continue
        done.add(xp_file)

        missing = [f for f in (integrated_file, raw_file) if not os.path.isfile(f)]
        if missing:
            print(f"{gridname}: file(s) not found, skipped: {', '.join(missing)}")
            continue
        if os.path.isfile(xp_file) and not args.overwrite:
            print(f"{gridname}: {xp_file} already exists, skipped (use --overwrite to rebuild).")
            continue

        print(f"\n=== {gridname} ===")
        build_xp_grid(integrated_file, raw_file, outfile=xp_file, batch_size=args.batch_size)


if __name__ == '__main__':
    main()
