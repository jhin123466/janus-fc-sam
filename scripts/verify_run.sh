#!/bin/bash
# fc 候选 Top20 DFT 验证: xTB 优化 -> G16 B3LYP/def2svp 单点 -> 提取 HOMO/LUMO/偶极
set -u
export g16root=${g16root:-/opt}
export GAUSS_EXEDIR=${GAUSS_EXEDIR:-/opt/g16/bsd:/opt/g16}
# Paths are taken from the environment; override everything on the command line:
#   V=/scratch/verify PY=/path/to/python NWORK=8 bash verify_run.sh
V=${V:-$PWD/dft_verify_top20}          # working dir (SMILES in, results out)
PY=${PY:-python}                        # python with rdkit + xtb bindings
G16=${G16:-/opt/g16/g16}
NWORK=${NWORK:-12}
mkdir -p "$V"
cd "$V"

echo "=== stage 1: xTB batch $(date) ==="
$PY xtb_opt_verify.py
echo "xtb count: $(ls xtb_geoms_verify/*_xtb.json 2>/dev/null | wc -l)"

echo "=== stage 2: gen .com files $(date) ==="
for J in xtb_geoms_verify/*_xtb.json; do
  k=$(basename "$J" _xtb.json)
  DIR=$V/$k
  mkdir -p $DIR/scratch
  if [ -f "$DIR/$k.com" ]; then continue; fi
  $PY - "$J" "$DIR/$k.com" <<'PYEOF'
import json, sys, os
data = json.load(open(sys.argv[1]))
sym = data["sym"]; pos = data["pos"]
with open(sys.argv[2], "w") as f:
    f.write("%nprocshared=32\n%mem=56GB\n%chk=" + sys.argv[2].replace(".com", ".chk") + "\n")
    f.write("#p b3lyp/def2svp int=ultrafine nosymm\n\n")
    f.write(os.path.basename(sys.argv[2]).replace(".com", "") + " fc-verify DFT\n\n")
    f.write("0 1\n")
    for s, p in zip(sym, pos):
        f.write(f"{s} {p[0]:.8f} {p[1]:.8f} {p[2]:.8f}\n")
    f.write("\n")
PYEOF
done
echo "com files: $(ls */v*.com 2>/dev/null | wc -l)"

echo "=== stage 3: 12-worker G16 pool $(date) ==="
worker() {
  local w=$1
  while true; do
    TASK=""
    for J in xtb_geoms_verify/*_xtb.json; do
      k=$(basename "$J" _xtb.json)
      if [ ! -f "$V/$k/$k.log" ] && [ ! -f "$V/.lock_$k" ]; then
        touch "$V/.lock_$k"
        TASK=$k; break
      fi
    done
    [ -z "$TASK" ] && break
    DIR=$V/$TASK
    echo "[w$w] start $TASK $(date +%H:%M:%S)"
    ( cd $DIR && export GAUSS_SCRDIR=$DIR/scratch && $G16 $TASK.com > $TASK.log 2>&1 )
    echo "[w$w] done $TASK RC=$? $(date +%H:%M:%S)"
    rm -f "$V/.lock_$TASK"
  done
  echo "[w$w] exit"
}
for w in $(seq 1 $NWORK); do
  worker $w &
done
wait

echo "=== stage 4: extract $(date) ==="
$PY - <<'PYEOF2'
import re, glob, os, csv
EV = 27.2114
rows = []
for log in sorted(glob.glob("v*/v*.log")):
    tag = os.path.dirname(log)
    txt = open(log, errors="ignore").read()
    if "Normal termination" not in txt:
        rows.append({"tag": tag, "status": "abnormal"}); continue
    occ = re.findall(r"Alpha\s+occ\.\s+eigenvalues\s+--(.*)", txt)
    virt = re.findall(r"Alpha\s+virt\.\s+eigenvalues\s+--(.*)", txt)
    dm = re.search(r"Dipole.*?Tot\s*(-?\d+\.\d+)\s+(-?\d+\.\d+)\s+(-?\d+\.\d+)", txt, re.S)
    smi = ""
    jf = os.path.join(os.path.dirname(log), "..", "xtb_geoms_verify", tag + "_xtb.json")
    jf2 = os.path.join("xtb_geoms_verify", tag + "_xtb.json")
    try:
        smi = json.load(open(jf2))["smiles"]
    except Exception:
        pass
    homo = float(occ[-1].split()[-1]) * EV
    lumo = float(virt[0].split()[0]) * EV
    dip = (float(dm.group(1))**2 + float(dm.group(2))**2 + float(dm.group(3))**2) ** 0.5 if dm else float("nan")
    rows.append({"tag": tag, "status": "OK", "smiles": smi,
                 "HOMO_eV": round(homo, 3), "LUMO_eV": round(lumo, 3),
                 "gap_eV": round(lumo - homo, 3), "Dipole_D": round(dip, 2)})
with open("verify_results.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["tag", "status", "smiles", "HOMO_eV", "LUMO_eV", "gap_eV", "Dipole_D"])
    w.writeheader()
    for r in rows: w.writerow(r)
print("extracted:", len(rows))
PYEOF2
echo "=== ALL DONE $(date) ==="
