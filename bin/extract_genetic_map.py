#!/usr/bin/env python3
"""Extract one chromosome from the Beagle GRCh38 PLINK-format genetic map archive."""

import argparse
import zipfile


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--zip", required=True)
    parser.add_argument("--chr", required=True, help="chromosome name such as chr15")
    parser.add_argument("--out", required=True)
    args = parser.parse_args()

    member = f"no_chr_in_chrom_field/plink.{args.chr}.GRCh38.map"
    with zipfile.ZipFile(args.zip) as archive:
        with open(args.out, "wb") as out:
            out.write(archive.read(member))


if __name__ == "__main__":
    main()
