#!/usr/bin/env python3
# WHO ATC codes of the approved DGIdb (ChEMBL) drugs, from the ChEMBL web services. Used to call a drug anti-cancer
# (ATC L01 antineoplastic agents or L02 endocrine therapy of cancer), in place of the DGIdb anti_neoplastic flag, which
# also marks e.g. metformin and aspirin.
# Lookup per DGIdb drug name: (1) ChEMBL molecule with that preferred name; (2) if it has no ATC code, its parent
# molecule (salts and hydrates carry the code on the parent); (3) if still none, the name without salt or form words
# (e.g. "DACOMITINIB ANHYDROUS" -> "DACOMITINIB") and that molecule's parent.
# Inputs: CANCER_TARGET_RESOURCES/DGIdb/interactions_2026-10-20.tsv
# Outputs: CANCER_TARGET_RESOURCES/ChEMBL_ATC/drug_atc_<date>.tsv (Drug, ChEMBL_id, ATC_source_id, ATC, Lookup);
#          a line in CANCER_TARGET_RESOURCES/download_log.tsv (date, URL, file, bytes, MD5)
# Usage: python3 -I 05_cancer/01_download_chembl_atc.py

import csv, datetime, hashlib, json, os, re, time, urllib.parse, urllib.request

# Resources folder; ChEMBL molecule endpoint; fields returned; names per request
RES = os.path.join(os.environ["SCMP_DATA_ROOT"], "CANCER_TARGET_RESOURCES")
API = "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
FIELDS = "molecule_chembl_id,pref_name,atc_classifications,molecule_hierarchy"
BATCH = 40
# Salt and form words removed from the end of a name in step 3
SALT_WORDS = {"ANHYDROUS", "HYDROCHLORIDE", "DIHYDROCHLORIDE", "MESYLATE", "DIMESYLATE", "SULFATE", "SODIUM", "POTASSIUM",
              "CALCIUM", "MALEATE", "TARTRATE", "BITARTRATE", "CITRATE", "ACETATE", "PHOSPHATE", "TOSYLATE", "TOSILATE",
              "BESYLATE", "FUMARATE", "SUCCINATE", "HYDROBROMIDE", "BROMIDE", "CHLORIDE", "MONOHYDRATE", "HYDRATE",
              "DIHYDRATE", "TRIHYDRATE", "SESQUIHYDRATE", "HEMIHYDRATE", "MALATE", "LACTATE", "DIPROPIONATE", "PROPIONATE",
              "HYCLATE", "MAGNESIUM", "DISODIUM", "MEGLUMINE", "HEMIFUMARATE", "ESYLATE", "NITRATE", "OXALATE", "PAMOATE",
              "METHYLSULFATE", "BENZOATE", "ESTOLATE", "STEARATE", "DECANOATE", "VALERATE", "FREE", "BASE", "ACID"}


def get(params):
    """One ChEMBL API call (three attempts); returns the molecules."""
    url = API + "?" + urllib.parse.urlencode(params)
    # Retry after 5, 10, 15 s; error after the third failure
    for attempt in range(3):
        try:
            with urllib.request.urlopen(url, timeout=120) as r:
                return json.load(r)["molecules"]
        except Exception:
            time.sleep(5 * (attempt + 1))
    raise RuntimeError("ChEMBL request failed: " + url)


def by_field(field, values):
    """Molecules whose field is in values, in batches; dict value -> molecule."""
    out = {}
    values = sorted(set(values))
    for i in range(0, len(values), BATCH):
        # Key: upper-case preferred name or ChEMBL id; first molecule per key kept; short pause between requests
        for m in get({field + "__in": ",".join(values[i:i + BATCH]), "only": FIELDS, "limit": 1000}):
            key = (m["pref_name"] or "").upper() if field == "pref_name" else m["molecule_chembl_id"]
            out.setdefault(key, m)
        time.sleep(0.3)
    return out


def strip_salt(name):
    """Name without trailing salt or form words."""
    words = name.split()
    # Drop salt words from the end, keeping at least one word
    while len(words) > 1 and words[-1] in SALT_WORDS:
        words = words[:-1]
    return " ".join(words)


# Approved ChEMBL drugs with a defined interaction type (the druggability definition)
with open(os.path.join(RES, "DGIdb", "interactions_2026-10-20.tsv")) as f:
    drugs = sorted({r["drug_name"].upper() for r in csv.DictReader(f, delimiter="\t")
                    if r["approved"] == "TRUE" and r["interaction_source_db_name"] == "ChEMBL"
                    and r["interaction_type"] not in ("", "NULL") and r["drug_name"]})
print(len(drugs), "drugs")

# (1) exact names; (2) parents of those without ATC
mol = by_field("pref_name", drugs)
parents = by_field("molecule_chembl_id", [m["molecule_hierarchy"]["parent_chembl_id"] for m in mol.values()
                                          if not m["atc_classifications"] and m.get("molecule_hierarchy")])
# (3) names without salt words, and their parents
base = {d: strip_salt(d) for d in drugs}
# Only names that changed are looked up again
need = [b for d, b in base.items() if b != d]
mol_base = by_field("pref_name", need)
parents.update(by_field("molecule_chembl_id", [m["molecule_hierarchy"]["parent_chembl_id"] for m in mol_base.values()
                                               if not m["atc_classifications"] and m.get("molecule_hierarchy")]))


def atc_of(m, how):
    """ATC codes of a molecule or of its parent, with the lookup used."""
    if m is None:
        return None
    # The molecule's own codes, else its parent's
    if m["atc_classifications"]:
        return m["molecule_chembl_id"], m["atc_classifications"], how
    p = parents.get((m.get("molecule_hierarchy") or {}).get("parent_chembl_id"))
    if p and p["atc_classifications"]:
        return p["molecule_chembl_id"], p["atc_classifications"], how + "_parent"
    return None


# Output file named with today's date
date = datetime.date.today().isoformat()
out_dir = os.path.join(RES, "ChEMBL_ATC")
os.makedirs(out_dir, exist_ok=True)
out = os.path.join(out_dir, "drug_atc_%s.tsv" % date)
n_found = 0
with open(out, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(["Drug", "ChEMBL_id", "ATC_source_id", "ATC", "Lookup"])
    # One row per drug: exact-name lookup first, then the name without salt words
    for d in drugs:
        m = mol.get(d)
        hit = atc_of(m, "name") or atc_of(mol_base.get(base[d]), "base_name")
        n_found += hit is not None
        w.writerow([d, m["molecule_chembl_id"] if m else "", hit[0] if hit else "", ";".join(sorted(hit[1])) if hit else "",
                    hit[2] if hit else "not_found"])
print(n_found, "of", len(drugs), "drugs with an ATC code ->", out)

# Download log
with open(out, "rb") as f:
    md5 = hashlib.md5(f.read()).hexdigest()
with open(os.path.join(RES, "download_log.tsv"), "a") as f:
    f.write("\t".join([datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"), API + " (ATC per DGIdb drug name)", out,
                       str(os.path.getsize(out)), md5]) + "\n")
