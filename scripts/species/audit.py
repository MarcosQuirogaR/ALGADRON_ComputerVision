"""Flag mounds whose image contradicts the mounting plan.

The plans for V02-V05 are marked "planned, pending execution" and no execution
record was delivered. A mound is flagged as a probable mounting deviation when,
in the leave-one-visit-out run on plan labels, SVM, RF and LDA all predict a
species other than the planned one and the SVM majority over the mound's core
pixels is at least VOTE_MIN. Flagged mounds are excluded from training in the
cleaned run and reported separately; they are never relabelled.
"""

from __future__ import annotations

import json

from scenes import CACHE

VOTE_MIN = 0.8


def main():
    r = json.loads((CACHE / "classify_results_plan.json").read_text())
    res = json.loads((CACHE / "mounds.json").read_text())
    flagged = []
    for v, x in r["lovo"]["SVM"]["per_visit"].items():
        info = {m["slot"]: m for m in res[v]["mounds"]}
        others = {name: {k: p for k, t, p, f in r["lovo"][name]["per_visit"][v]["mounds"]} for name in ("RF", "LDA")}
        for k, t, p, f in x["mounds"]:
            if t != p and f >= VOTE_MIN and all(others[n][k] != t for n in others):
                m = info[k % 100]
                flagged.append({"visit": v, "slot": k % 100, "block": m["block"], "position": m["position"],
                                "plan": m["species_code"], "svm_pred": f"SP{p + 1}", "svm_vote": round(f, 3),
                                "rf_pred": f"SP{others['RF'][k] + 1}", "lda_pred": f"SP{others['LDA'][k] + 1}"})
    (CACHE / "flagged.json").write_text(json.dumps(flagged, indent=1))
    for f in flagged:
        print(f)


if __name__ == "__main__":
    main()
