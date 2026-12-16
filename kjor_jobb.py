#!/usr/bin/env python3
"""Kjør en jobbfil: python kjor_jobb.py jobb.json resultat/ [--maks N] && python lag_rapport.py resultat/"""
import argparse, logging, sys, pathlib
sys.path.insert(0, str(pathlib.Path(__file__).parent))
from avaveg.kjor import kjor


def main():
    p = argparse.ArgumentParser(); p.add_argument("jobb"); p.add_argument("ut")
    p.add_argument("--maks", type=int, default=None, help="Maks antall kjøringer (test)")
    a = p.parse_args()
    logging.basicConfig(level=logging.INFO, format="%(asctime)s %(message)s")
    print("Ferdig:", kjor(a.jobb, a.ut, a.maks))


if __name__ == "__main__":  # nødvendig på Windows: parallelle prosesser starter med spawn og importerer denne fila
    import multiprocessing
    multiprocessing.freeze_support()
    main()
