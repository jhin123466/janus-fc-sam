import re, glob, os, csv, json
EV = 27.2114
rows = []
for log in sorted(glob.glob("v*/v*.log")):
    tag = os.path.dirname(log)
    txt = open(log, errors="ignore").read()
    if "Normal termination" not in txt:
        rows.append({"tag": tag, "status": "abnormal", "smiles": ""}); continue
    occ = re.findall(r"Alpha\s+occ\.\s+eigenvalues\s+--(.*)", txt)
    virt = re.findall(r"Alpha\s+virt\.\s+eigenvalues\s+--(.*)", txt)
    dm = re.search(r"Tot=\s*(-?\d+\.\d+)", txt)
    smi = ""
    try:
        smi = json.load(open(os.path.join("xtb_geoms_verify", tag + "_xtb.json")))["smiles"]
    except Exception as e:
        print("json fail", tag, e)
    homo = float(occ[-1].split()[-1]) * EV
    lumo = float(virt[0].split()[0]) * EV
    dip = float(dm.group(1)) if dm else float("nan")
    rows.append({"tag": tag, "status": "OK", "smiles": smi,
                 "HOMO_eV": round(homo, 3), "LUMO_eV": round(lumo, 3),
                 "gap_eV": round(lumo - homo, 3), "Dipole_D": round(dip, 2)})
with open("verify_results.csv", "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=["tag", "status", "smiles", "HOMO_eV", "LUMO_eV", "gap_eV", "Dipole_D"])
    w.writeheader()
    for r in rows: w.writerow(r)
print("extracted:", len(rows), "| dip missing:", sum(1 for r in rows if r["status"] == "OK" and r["Dipole_D"] != r["Dipole_D"]))
