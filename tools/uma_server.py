#!/usr/bin/env python3
"""Energy/force server for conformational.x (engine = 'uma').

Loads a fairchem UMA model once and answers requests coming from
conformational.x through two named pipes (FIFOs).

Protocol (text, one request at a time):
  request : "CALC nat pbc1 pbc2 pbc3 charge spin"
            3 lines with the cell vectors a1, a2, a3 (Angstrom)
            nat lines "Z x y z" (Angstrom)
  answer  : "OK energy nat" followed by nat lines "fx fy fz" (eV, eV/A)
            or "ERR message"
  "STOP" terminates the server.

Models: any fairchem pretrained name (uma-s-1p1, uma-m-1p1, ...), tasks
oc20 (catalysis/surfaces), omat, omol, odac, omc. The UMA checkpoints are
gated on Hugging Face: run `huggingface-cli login` once, or set HF_TOKEN.
For tests without UMA weights use --model emt (ASE EMT potential).
"""
import argparse
import sys
import traceback

import numpy as np
from ase import Atoms


def build_calculator(model, task, device):
    if model.lower() == "emt":
        from ase.calculators.emt import EMT
        return EMT()
    if model.lower() == "lj":
        from ase.calculators.lj import LennardJones
        return LennardJones()
    from fairchem.core import FAIRChemCalculator, pretrained_mlip
    predictor = pretrained_mlip.get_predict_unit(model, device=device)
    return FAIRChemCalculator(predictor, task_name=task)


def tf(tok):
    return tok.strip().upper().startswith("T")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--model", default="uma-s-1p1")
    ap.add_argument("--task", default="oc20")
    ap.add_argument("--device", default="cpu")
    ap.add_argument("--input", required=True)
    ap.add_argument("--output", required=True)
    args = ap.parse_args()

    fin = open(args.input, "r")          # same opening order as the Fortran side
    fout = open(args.output, "w")
    try:
        calc = build_calculator(args.model, args.task, args.device)
    except Exception:
        traceback.print_exc()
        fout.write("ERR cannot load model\n")
        fout.flush()
        return 1
    print(f"uma_server: model={args.model} task={args.task} device={args.device}", flush=True)
    fout.write("READY\n")
    fout.flush()

    ncalls = 0
    while True:
        header = fin.readline()
        if not header:
            break
        tok = header.split()
        if not tok:
            continue
        if tok[0] == "STOP":
            break
        if tok[0] != "CALC":
            fout.write("ERR bad request\n")
            fout.flush()
            continue
        nat = int(tok[1])
        pbc = [tf(t) for t in tok[2:5]]
        charge = float(tok[5])
        spin = int(tok[6])
        cell = np.array([[float(x) for x in fin.readline().split()] for _ in range(3)])
        z = np.zeros(nat, dtype=int)
        pos = np.zeros((nat, 3))
        for i in range(nat):
            p = fin.readline().split()
            z[i] = int(p[0])
            pos[i] = [float(x) for x in p[1:4]]
        try:
            atoms = Atoms(numbers=z, positions=pos, cell=cell, pbc=pbc)
            atoms.info["charge"] = int(round(charge))
            atoms.info["spin"] = max(1, spin)
            atoms.calc = calc
            e = atoms.get_potential_energy()
            f = atoms.get_forces()
            fout.write(f"OK {e:.12f} {nat}\n")
            for fi in f:
                fout.write(f"{fi[0]:.10e} {fi[1]:.10e} {fi[2]:.10e}\n")
        except Exception as exc:
            traceback.print_exc()
            fout.write(f"ERR {exc}\n")
        fout.flush()
        ncalls += 1
    print(f"uma_server: {ncalls} calls, bye", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
