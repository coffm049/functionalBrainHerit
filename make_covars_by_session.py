#!/usr/bin/env python3
"""Build per-session Covars2_<ses>.csv from ABCD 7.0 tabulated data.

Twin scripts (FCs/gordon/twinEsts.R, FCs/probaConns/twinEsts.R) read
Covars2.csv with columns:
  FID, IID, site_id_l, age, female, household.income, high.educ,
  genetic_zygosity_status_1   (subset actually used)
This script discovers the DEAP equivalents by scanning TSV headers under
the tabulated root, merges on participant_id + session_id, and writes one
Covars2_<ses>.csv per session in the ORIGINAL Covars2 column order (all 31
columns; columns we cannot source are NA and listed at the end -- see
DEAP_VARIABLES_NEEDED.md, which this script can also print).

Known-good DEAP names (from ../GDCGenomicsQC configs, verified there):
  participant_id, session_id==ses-XXA filters,
  ab_g_dyn__visit_age, ab_g_dyn__design_site, ab_g_stc__site,
  ab_g_stc__cohort_sex, ab_g_stc__design_id__fam

Usage:
  python make_covars_by_session.py --sessions ses-02A ses-04A ses-06A
  python make_covars_by_session.py --list-variables   # print needed list only
  python make_covars_by_session.py --sessions ses-02A --overrides overrides.json
"""
import argparse, glob, json, os, re, sys
import pandas as pd

TABROOT = "/projects/regulated/cdni-nih-bdc/shared/data/ABCD/7.0_ABCD_tabulated_data"
OUTDIR_DEFAULT = "/projects/standard/rando149/coffm049/ABCD/Workflow/02_Phenotypes"

# Original Covars2.csv header (verbatim, provided by user).
COVARS2_COLS = [
    "FID", "IID", "rel_group_id", "site_id_l", "age", "female",
    "household.income", "high.educ", "race_ethnicity",
    "mri_info_manufacturer", "anthro_height_calc",
    "genetic_paired_subjectid_4", "genetic_pi_hat_1", "genetic_pi_hat_2",
    "genetic_pi_hat_3", "genetic_pi_hat_4", "genetic_zygosity_status_1",
    "genetic_zygosity_status_2", "genetic_zygosity_status_3",
    "genetic_zygosity_status_4", "genetic_ancestry_factor_african",
    "genetic_ancestry_factor_european",
    "genetic_ancestry_factor_east_asian",
    "genetic_ancestry_factor_american", "genetic_paired_subjectid_1",
    "genetic_paired_subjectid_2", "genetic_paired_subjectid_3",
    "rel_relationship", "rel_ingroup_order",
]

# Columns the pipeline actually consumes; everything else is carried as NA.
NEEDED = {
    "FID":   [r"ab_g_stc__design_id__fam", r"design_id__fam", r"^fid$"],
    "IID":   [r"^participant_id$"],
    "age":   [r"ab_g_dyn__visit_age", r"visit_age"],
    "female": [r"ab_g_stc__cohort_sex", r"cohort_sex", r"^sex$"],
    "site_id_l": [r"ab_g_dyn__design_site", r"ab_g_stc__site$",
                  r"design_site", r"__site$"],
    "household.income": [r"ab_g_dyn__cohort_income__hhold__3lvl", r"income"],
    # Primary: dynamic per-session caregiver education (1-5, ~99% coverage at
    # ses-02A). Fallback: ab_p_screen__edu_001 (ses-00S only, ~16% coverage --
    # carried forward if ever selected; too sparse to be primary).
    "high.educ": [r"ab_g_dyn__cohort_edu__cgs", r"ab_p_screen__edu_001", r"educ"],
    "genetic_zygosity_status_1": [r"gn_y_genrel_zyg__01", r"zygos"],
}

NEEDED_LIST = """\
DEAP variables needed (translate these; exact 7.0 column names wanted):
  1. participant_id                                  -> IID   (join key, exists)
  2. session_id == ses-02A / ses-04A / ses-06A       -> filter (exists)
  3. ab_g_dyn__visit_age                             -> age   (exists, per-session)
  4. ab_g_stc__cohort_sex                            -> female (exists; need value coding)
  5. ab_g_dyn__design_site / ab_g_stc__site          -> site_id_l (exists)
  6. ab_g_stc__design_id__fam                        -> FID   (exists)
  7. ab_g_dyn__cohort_income__hhold__3lvl            -> household.income  (provided)
  8. ab_g_dyn__cohort_edu__cgs (1-5, per-session)    -> high.educ         (provided; fallback ab_p_screen__edu_001)
  9. gn_y_genrel_zyg__01                             -> genetic_zygosity_status_1 (provided)
 10. family/household ID for twin pairing            -> rel_group_id      (TRANSLATE; optional)
Any session-varying file is fine (discovery scans every TSV header under the
tabulated root); static (baseline-only) variables are also fine -- pass
--overrides with {"household.income": {"file": "...", "column": "..."}}.
"""


def norm_iid(v):
    s = str(v)
    for p in ("sub-", "NDAR_INV", "NDARINV"):
        if s.startswith(p):
            s = s[len(p):]
    s = re.sub(r"_ses-.*$", "", s)
    return "sub-" + s


def scan_headers(tabroot):
    """Yield (path, header list) for every .tsv under tabroot (maxdepth via glob)."""
    for path in sorted(glob.glob(os.path.join(tabroot, "**", "*.tsv"), recursive=True)):
        try:
            with open(path, encoding="utf-8", errors="ignore") as fh:
                header = fh.readline().rstrip("\n\r").split("\t")
        except OSError:
            continue
        yield path, header


def find_column(concept, patterns, headers_by_file):
    # Patterns in priority order: exact DEAP names beat loose regexes, across all files.
    for p in patterns:
        for path, cols in headers_by_file:
            for c in cols:
                if re.search(p, c, re.I):
                    return path, c
    return None, None


# ab_g_stc__cohort_sex coding: 1 = Male, 2 = Female (ABCD 7.0 documentation).
FEMALE_MAP = {"female": 1, "f": 1, "true": 1, "2": 1, "male": 0, "m": 0,
              "false": 0, "1": 0, "0": 0}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--sessions", nargs="+", default=["ses-02A", "ses-04A", "ses-06A"])
    ap.add_argument("--tabroot", default=TABROOT)
    ap.add_argument("--outdir", default=OUTDIR_DEFAULT)
    ap.add_argument("--overrides", default=None,
                    help='JSON {"concept": {"file": path, "column": name}}')
    ap.add_argument("--list-variables", action="store_true")
    a = ap.parse_args()

    if a.list_variables:
        print(NEEDED_LIST)
        return

    overrides = {}
    if a.overrides:
        overrides = json.load(open(a.overrides))

    headers = list(scan_headers(a.tabroot))
    print(f"scanned {len(headers)} TSV headers under {a.tabroot}")
    mapping = {}
    missing = []
    for concept, pats in NEEDED.items():
        if concept in overrides:
            mapping[concept] = (overrides[concept]["file"], overrides[concept]["column"])
            continue
        path, col = find_column(concept, pats, headers)
        mapping[concept] = (path, col)
        if not col:
            missing.append(concept)
        print(f"  {concept:28s} -> {col}  ({os.path.basename(path) if path else 'NOT FOUND'})")

    # Load each needed source file once (only usecols we use).
    frames = {}
    for concept, (path, col) in mapping.items():
        if path and path not in frames:
            frames[path] = pd.read_csv(path, sep="\t", dtype=str, low_memory=False)
    if "participant_id" not in frames.get(next(iter(frames), ""), pd.DataFrame()).columns:
        pass  # per-file session_id columns handled below

    for ses in a.sessions:
        base = None
        for concept in ("IID",):
            path, col = mapping[concept]
            df = frames[path].copy()
            keep = [c for c in ("participant_id", "session_id") if c in df.columns]
            base = df[keep].copy()
            if "session_id" in base.columns:
                base = base[base["session_id"] == ses]
            base["IID"] = base["participant_id"].map(norm_iid)
            base = base.drop_duplicates("IID")
        out = pd.DataFrame(index=base.index)
        out["IID"] = base["IID"].values
        for concept, (path, col) in mapping.items():
            if concept == "IID" or not col:
                continue
            df = frames[path]
            sub = df.copy()
            if "session_id" in sub.columns and sub["session_id"].nunique() > 1:
                filt = sub[sub["session_id"] == ses]
                # Static concepts (e.g. high.educ measured only at ses-00S):
                # if this session has no rows, carry forward the ses-00S row.
                if filt.empty and concept in ("high.educ", "genetic_zygosity_status_1"):
                    filt = sub[sub["session_id"] == "ses-00S"]
                    if filt.empty:
                        filt = sub
                    print(f"  [{ses}] {concept}: no {ses} rows, carried forward "
                          f"from {sorted(sub['session_id'].dropna().unique())[:3]}")
                sub = filt
            if "participant_id" not in sub.columns:
                print(f"  !! {path} has no participant_id; skipping merge for {concept}")
                continue
            sub = sub.assign(IID=sub["participant_id"].map(norm_iid)).drop_duplicates("IID")
            m = dict(zip(sub["IID"], sub[col]))
            vals = out["IID"].map(m)
            if concept == "female":
                vals = vals.map(lambda v: FEMALE_MAP.get(str(v).strip().lower(), v))
                print(f"  [{ses}] female raw values: {sorted(set(sub[col].dropna().unique()))[:8]}")
            if concept in ("household.income", "high.educ"):
                # DEAP missing codes 777 (decline) / 999 (don't know) -> NA.
                # Twin scripts drop_na() the covars, so these must not stay numeric.
                vals = vals.replace({"777": pd.NA, "999": pd.NA, "777.0": pd.NA, "999.0": pd.NA})
            if concept == "genetic_zygosity_status_1":
                # gn_y_genrel_zyg__01 coding ASSUMED 1=MZ, 2=DZ (counts: 838/1288/1546/NaN^2).
                # twinEsts.R matches grepl("mono"/"di"), so emit MZ/DZ strings; others NA
                # (twin base then keeps only MZ/DZ pairs). VERIFY against DEAP dictionary.
                vals = vals.map({"1": "MZ", "2": "DZ"}).fillna(pd.NA)
                print(f"  [{ses}] zygosity raw values: {sorted(set(sub[col].dropna().unique()))[:8]} -> MZ/DZ recode applied")
            print(f"  [{ses}] {concept}: coverage {vals.notna().mean():.1%}")
            out[concept] = vals.values
        # FID fallback: filtered_ids.tsv is session-less FID<TAB>sub-<iid>.
        if "FID" not in out.columns or out["FID"].isna().all():
            print(f"  [{ses}] FID not sourced from tabulated data; fill from filtered_ids.tsv")

        final = pd.DataFrame({c: out[c] if c in out.columns else pd.NA
                              for c in COVARS2_COLS})
        outpath = os.path.join(a.outdir, f"Covars2_{ses}.csv")
        final.to_csv(outpath, index=False)
        print(f"wrote {outpath}: {len(final)} rows")

        # MASH covar file: underscore names as used in FCs/gordon/*.json
        # (qcovar age/household_income; covar_discrete female/high_educ/
        # household_income; random_groups abcd_site). One row per subject in
        # this session; join to filtered_ids_<ses>.tsv happens inside MASH.
        def col(name, aliases=()):
            for n in (name, *aliases):
                if n in out.columns:
                    return out[n]
            return pd.Series(pd.NA, index=out.index)

        mash = pd.DataFrame({
            "FID": col("FID"), "IID": out["IID"],
            "age": col("age"), "female": col("female"),
            "abcd_site": col("site_id_l"),
            "household_income": col("household.income"),
            "high_educ": col("high.educ"),
        }).drop_duplicates("IID")
        mashpath = os.path.join(a.outdir, f"CovarsMASH_{ses}.tsv")
        mash.to_csv(mashpath, sep="\t", index=False)
        print(f"wrote {mashpath}: {len(mash)} rows")

    if missing:
        print("\nMISSING concepts (need DEAP translation, see --list-variables):")
        for m in missing:
            print(f"  - {m}")
        print(NEEDED_LIST)
        sys.exit(2)


if __name__ == "__main__":
    main()
