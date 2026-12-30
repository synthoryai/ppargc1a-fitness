"""PPARGC1A change versus exercise response from GEO fields and frozen RMA summaries."""
import hashlib
import json
import math
import re
import tarfile
import xml.etree.ElementTree as ET

import numpy as np
from scipy import stats


def require(ok, reason):
    if not ok:
        raise ValueError(reason)


def check_order(ids, digest):
    require(hashlib.sha256("\n".join(ids).encode("ascii")).hexdigest() == digest,
            "Sample order differs from the normalized RNA roster")


def check_cel(sample, filename):
    links = [item.text.strip().split("/")[-1] for item in sample.findall(".//{*}Supplementary-Data")
             if item.text and item.text.strip().lower().endswith(".cel.gz")]
    require(links == [filename], "Unexpected CEL file")


def family(files, series, n):
    name = series + "_family.xml"
    with tarfile.open(files[name + ".tgz"], "r:gz") as archive:
        matches = [m for m in archive if m.name == name and m.isfile()]
        require(len(matches) == 1, "Ambiguous family XML")
        xml = ET.parse(archive.extractfile(matches[0]))
    samples = xml.findall("./{*}Sample")
    by_id = {sample.attrib["iid"]: sample for sample in samples}
    require(len(by_id) == len(samples) == n, "Unexpected sample roster")
    return by_id


def measures(sample, source, platform, tags):
    require(sample.findtext(".//{*}Source") == source, "Unexpected visit source")
    require(sample.find("./{*}Platform-Ref").attrib["ref"] == platform, "Platform mismatch")
    result = []
    for key in tags:
        values = [item.text for item in sample.findall(".//{*}Characteristics")
                  if item.get("tag", "").casefold() == key]
        require(len(values) == 1, "Absent or duplicated endpoint field")
        number = float(values[0])
        require(math.isfinite(number) and number > 0, "Invalid endpoint")
        result.append(number)
    return result


def stockholm(files):
    parent = family(files, "GSE35661", 65)
    pre = family(files, "GSE18583", 41)
    post = family(files, "GSE35659", 24)
    require(not pre.keys() & post.keys() and pre.keys() | post.keys() == parent.keys(),
            "Stockholm subseries mismatch")
    tags = ("vo2max per kg", "vo2 end (l/min)", "body mass")
    visits = {}
    ids = {}
    excluded = 0
    for records, source, platform, parity in (
        (pre, "resting skeletal muscle", "GPL9454", 1),
        (post, "Resting human skeletal muscle after endurance training", "GPL570", 0),
    ):
        for gsm, sample in records.items():
            title = sample.findtext("./{*}Title")
            require(parent[gsm].findtext("./{*}Title") == title, "Conflicting Stockholm title")
            if parity == 1 and title.startswith("baseline sample Grp2_"):
                excluded += 1
                continue
            match = re.fullmatch(r"baseline sample Grp1_p(\d+)", title)
            require(match, "Unknown Stockholm visit")
            key = int(match[1])
            require(key % 2 == parity and key not in visits, "Stockholm visit mismatch")
            ids[key] = gsm
            check_cel(sample, f"{gsm}.CEL.gz")
            visits[key] = measures(sample, source, platform, tags)
            require(visits[key] == measures(parent[gsm], source, platform, tags),
                    "Conflicting parent and subseries fields")
    require(set(visits) == set(range(1, 49)), "Incomplete Stockholm pairs")
    check_order([ids[k] for k in sorted(ids)],
                "ce136172da25beec14f24a4e3e57efaea22913c4897b8e0ec07a85564f17391e")
    return np.array([visits[k] for k in sorted(visits)]).reshape(24, 2, 3), excluded


def sao_paulo(files):
    visits = {}
    roster = {}
    tags = ("vo2peak (ml/min/kg)", "vo2peak (l/min)", "body weight")
    for sample in family(files, "GSE111551", 26).values():
        title = sample.findtext("./{*}Title")
        match = re.fullmatch(r"(\d+)M([ab]): muscle RNA_(baseline|posttraining)_\1", title)
        require(match, "Unknown training visit")
        k, visit = int(match[1]), match[2]
        gsm = sample.attrib["iid"]
        check_cel(sample, f"{gsm}_{k}M{visit}.CEL.gz")
        roster[k, visit] = gsm
        require((visit == "a") == (match[3] == "baseline") and (k, visit) not in visits,
                "Repeated or conflicting visit")
        time = "pretraining" if visit == "a" else "posttraining"
        visits[k, visit] = measures(sample, f"muscle, {time}, resting state", "GPL17586", tags)
    ids = sorted({k for k, visit in visits})
    require(len(ids) == 13 and all((k, t) in visits for k in ids for t in "ab"),
            "Incomplete training pairs")
    check_order([roster[k, t] for k in ids for t in "ab"],
                "caaffbd239d38cf6dbd34387a161d53deed892ec70e0703630deb929ed8af6e0")
    return np.array([[visits[k, t] for t in "ab"] for k in ids])


def fisher(r, n):
    require(n >= 4 and abs(r) < 1, "Check for deterministic correlation or short sample")
    width = 1.959964 / math.sqrt(n - 3)
    return math.tanh(math.atanh(r) - width), math.tanh(math.atanh(r) + width)


def analyze(record, feature, visits):
    require(record["feature"] == feature and record["visits"] == ["baseline", "followup"],
            "Mismatched molecular feature or time order")
    n = len(visits)
    rna = np.asarray(record["rna_log2"], dtype=float)
    require(rna.shape == (n, 2) and np.isfinite(rna).all(), "Invalid normalized features")
    require(visits.shape == (n, 2, 3) and np.isfinite(visits).all() and (visits > 0).all(),
            "Invalid endpoint visits")
    x = rna[:, 1] - rna[:, 0]
    y, absolute = (visits[:, 1, :2] - visits[:, 0, :2]).T
    require(all(np.ptp(z) > 0 for z in (x, y, absolute)), "Constant change")
    r, p = map(float, stats.pearsonr(x, y))
    lo, hi = fisher(r, n)
    r_abs = float(np.corrcoef(x, absolute)[0, 1])
    alo, ahi = fisher(r_abs, n)
    loo = [float(np.corrcoef(np.delete(x, j), np.delete(y, j))[0, 1]) for j in range(n)]
    require(np.isfinite(loo).all(), "Undefined leave-one-out calculation")
    relative, liters, kg = visits.transpose(2, 0, 1)
    bad = np.abs(1000 * liters / kg / relative - 1) > 0.01
    answer = dict(n=n, r=r, ci_low=lo, ci_high=hi, p_two_sided=p,
                  spearman=float(stats.spearmanr(x, y).statistic),
                  loo_min=min(loo), loo_max=max(loo),
                  sign_reversals=int(np.sum(np.sign(loo) != np.sign(r))),
                  n_absolute=n, r_absolute=r_abs, ci_absolute_low=alo, ci_absolute_high=ahi,
                  fold_ratio_r=float(np.corrcoef(np.exp2(x), y)[0, 1]),
                  same_listed_mass=int(sum(kg[:, 0] == kg[:, 1])),
                  baseline_over_one_pct=int(sum(bad[:, 0])), followup_over_one_pct=int(sum(bad[:, 1])))
    for key, change in (("mean_rna", x), ("mean_vo2_relative", y), ("mean_vo2_absolute", absolute)):
        center = float(change.mean())
        half = float(stats.t.ppf(.975, n - 1) * stats.sem(change))
        answer.update({key: center, key + "_low": center - half, key + "_high": center + half})
    return answer


def decide(cohorts):
    if all(c["r"] >= .5 and c["ci_low"] > 0 and c["loo_min"] > 0 for c in cohorts):
        return "Supported as a pilot signal"
    if any(c["ci_high"] < .5 for c in cohorts):
        return "Weakened for a large reproducible association"
    return "Inconclusive"


def run(files, progress):
    progress(0, "Checking the Stockholm parent and both subseries")
    visits, excluded = stockholm(files)
    progress(.4, "Checking paired training visits in Sao Paulo")
    other = sao_paulo(files)
    results = {}
    for i, (site, feature, data) in enumerate([
        ("stockholm", "219195_at", visits), ("sao_paulo", "TC04001084.hg.1", other)
    ]):
        progress(.65 + i * .15, f"Calculating changes and sensitivities for {len(data)} pairs")
        record = json.loads(files[site + ".json"].read_text(encoding="utf8"))
        results[site] = analyze(record, feature, data)
    decision = decide(list(results.values()))
    progress(1, "Checked the two-cohort decision")
    return {**results, "decision": decision, "baseline_only_excluded": excluded}
