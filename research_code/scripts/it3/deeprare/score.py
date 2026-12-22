#!/usr/bin/env python3
"""Score DeepRare outputs: is the true disease among its ranked top-5?

Parses the ranked list ("## **NAME** (Rank #k/5)") from each patient_<i>.json final answer, then asks
claude-haiku-5-5 (one call per case, JSON out) whether each proposed name is the SAME disease entity as the true
disease (synonym, or the same OMIM/Orphanet entry; a broader disease class or a different disease is NOT a match).
The judge sees only the names and the true OMIM entry, never the phenotype or the model's reasoning.
Writes <run>/scored.tsv (gene, disease, n_proposed, rank_of_true, proposals, parse_route) and prints recall@1/5.
    <sibling .venv-deeprare>/bin/python scripts/it3/deeprare/score.py --run data/interim/it3/deeprare
"""
import argparse, csv, glob, json, os, re, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import anthropic

ROOT = Path(__file__).resolve().parents[3]
for line in (ROOT / ".env").read_text().splitlines():
    if "=" in line and not line.startswith("#"):
        k, v = line.split("=", 1); os.environ.setdefault(k, v)
RANK = re.compile(r"##\s*\*{0,2}(.+?)\*{0,2}\s*\(Rank\s*#\s*(\d+)\s*/\s*\d+\)", re.I)
# Genotype-aware answers come from DeepRare's Exomiser prompt ("Use ** to tag each disease name"), so the layout varies between
# cases. Declared routes, each mapping rank number -> name; the route that yields the most ranks wins (ties: this order).
ROUTES = (
    ("numbered_bold", re.compile(r"^\s*(?:#+\s*)?\*\*\s*(\d+)\s*[.)]\s*(.+?)\s*\*\*", re.M)),            # **1. Name**
    ("number_then_bold", re.compile(r"^\s*(?:#+\s*)?(\d+)\s*[.)]\s*\*\*\s*(.+?)\s*\*\*", re.M)),        # 1. **Name**: ...
    ("rank_label", re.compile(r"^\s*#*\s*Rank\s*(\d+)\s*[:.)\-]\s*\*\*\s*(.+?)\s*\*\*", re.M | re.I)),                 # ## Rank 1: **Name**
    ("numbered_heading", re.compile(r"^\s*#+\s*(\d+)\s*[.)]\s*([^\n*]+?)\s*$", re.M)),                     # ## 1. Name
)


def answer_text(d: dict, which: str) -> str:
    """Final answer of a case. HPO-only runs store a string; genotype runs store the Exomiser step's dict (ai_diagnosis = final
    answer, preliminary_diagnosis = the phenotype-only answer of the same run)."""
    fd = d.get("final_diagnois", "")
    if isinstance(fd, dict):
        return fd.get("ai_diagnosis" if which == "final" else "preliminary_diagnosis", "") or ""
    if which != "final":
        raise SystemExit("--answer preliminary needs a genotype-mode run")
    return fd or ""


def parse_ranked(text: str) -> tuple[list[str], str]:
    """Ranked names (max 5) and the parse route. Declared order: 'Rank #k/5' headings, else the ROUTES above; no guessing otherwise."""
    found = sorted({(int(k), n.strip()) for n, k in RANK.findall(text)})
    if found:
        return [n for _, n in found][:5], "rank_heading"
    best, best_route = {}, "unparsed"
    for name, rx in ROUTES:
        d: dict[int, str] = {}
        for k, n in rx.findall(text):
            d.setdefault(int(k), n.strip().rstrip(":").strip())
        if len(d) > len(best):
            best, best_route = d, name
    return [best[k] for k in sorted(best)][:5], best_route


def judge(client, truth: str, gene: str, names: list[str], model: str = "claude-haiku-5-5", max_tokens: int = 6000,
          usage: list | None = None) -> tuple[list[bool], list[bool]]:
    """Two pre-declared match levels per proposal: strict = same OMIM/Orphanet entry (synonym allowed);
    lenient = strict, or the same named disease/syndrome with the subtype or locus left unspecified."""
    prompt = (f"True diagnosis: {truth}; causal gene: {gene}\nProposed diagnoses:\n" + "\n".join(f"{i+1}. {n}" for i, n in enumerate(names)) +
              "\n\nFor each proposal give two booleans. strict: it is the SAME disease entry as the true diagnosis (a synonym or the same "
              "OMIM/Orphanet entry; a different subtype, a broader category, a related or different disease is false). lenient: strict, OR the "
              "proposal names the same disease/syndrome without specifying the subtype or locus (e.g. 'Coffin-Siris syndrome' for 'Coffin-Siris "
              "syndrome 2'), provided it is not a different disease and the causal gene is not contradicted. Answer with JSON only: "
              "{\"strict\": [bool, ...], \"lenient\": [bool, ...]} with one boolean per proposal.")
    r = client.messages.create(model=model, max_tokens=max_tokens, messages=[{"role": "user", "content": prompt}])
    if usage is not None:
        usage.append((model, r.usage.input_tokens, r.usage.output_tokens))
    text = "".join(b.text for b in r.content if getattr(b, "type", "") == "text")
    hit = re.search(r"\{.*\}", text, re.S)
    if hit is None:
        raise RuntimeError(f"judge returned no JSON (stop_reason={r.stop_reason}): {text[:200]!r}")
    d = json.loads(hit.group(0))
    pad = lambda x: ([bool(v) for v in x][:len(names)] + [False] * len(names))[:len(names)]
    return pad(d["strict"]), pad(d["lenient"])


def judge_retry(client, truth, gene, names, tries=4, **kw):
    for t in range(tries):
        try:
            return judge(client, truth, gene, names, **kw)
        except Exception:
            if t == tries - 1:
                raise
            time.sleep(5 * (t + 1))


def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--run", required=True)
    ap.add_argument("--answer", choices=("final", "preliminary"), default="final",
                    help="genotype runs only: 'preliminary' scores the phenotype-only answer produced inside the same run")
    ap.add_argument("--out-name", default="scored.tsv"); ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--judge-model", default="claude-haiku-5-5",
                    help="judge model (iteration 5 scores both catalogues with claude-sonnet-5-5 into scored_sonnet.tsv)")
    ap.add_argument("--usage-out", default=None,
                    help="optional JSON file: judge calls, tokens and estimated US$ of THIS invocation (iteration 5 budget ledger)")
    a = ap.parse_args()
    usage: list = []
    run = Path(a.run); cases = json.loads((run / "cases.json").read_text())
    client = anthropic.Anthropic(api_key=os.environ["ANTHROPIC_API_KEY"])
    # judgments already in the output file are reused when the proposed names are identical (keeps earlier cases unchanged on extension)
    prev = {}
    if (run / a.out_name).exists():
        for r in csv.DictReader(open(run / a.out_name), delimiter="\t"):
            if "sample_id" in r:
                prev[(r["gene"], r["sample_id"])] = r
    work = []
    for c in cases:
        fs = glob.glob(str(run / "case/**" / f"patient_{c['index']}.json"), recursive=True)
        if not fs:
            continue
        d = json.load(open(fs[0], encoding="utf-8-sig"))
        text = answer_text(d, a.answer)
        # an empty answer is a technical failure (API timeout inside DeepRare), labelled so the analysis records it as missing
        names, route = parse_ranked(text) if text.strip() else ([], "empty")
        work.append((c, names, route))

    def score_one(w):
        c, names, route = w
        old = prev.get((c["gene"], c.get("sample_id")))
        if old is not None and old["proposals"] == " | ".join(names) and old.get("parse_route", route) == route:
            rank, rank_l = (int(old["rank_of_true"]) if old["rank_of_true"] != "" else None,
                            int(old["rank_of_true_lenient"]) if old["rank_of_true_lenient"] != "" else None)
        else:
            strict, lenient = (judge_retry(client, f"{c['disease_name']} ({c['disease_id']})", c["gene"], names, model=a.judge_model, usage=usage)
                               if names else ([], []))
            rank = next((i + 1 for i, ok in enumerate(strict) if ok), None)
            rank_l = next((i + 1 for i, ok in enumerate(lenient) if ok), None)
        row = {"gene": c["gene"], "disease_id": c["disease_id"], "disease_name": c["disease_name"], "n_proposed": len(names),
               "rank_of_true": rank if rank is not None else "",
               "rank_of_true_lenient": rank_l if rank_l is not None else "", "proposals": " | ".join(names)}
        extra = {k: c[k] for k in ("stratum", "population", "background_id", "sample_id") if k in c}   # genotype runs carry the background
        if extra:
            row = {**{k: row[k] for k in ("gene", "disease_id", "disease_name")}, **extra,
                   **{k: v for k, v in row.items() if k not in ("gene", "disease_id", "disease_name")}}
        row["parse_route"] = route
        return row

    with ThreadPoolExecutor(a.workers) as ex:
        rows = list(ex.map(score_one, work))
    with open(run / a.out_name, "w") as h:
        h.write("\t".join(rows[0]) + "\n" if rows else "")
        for r in rows:
            h.write("\t".join(str(v) for v in r.values()) + "\n")
    if a.usage_out:
        # same per-MTok prices as scripts/it4/deeprare_judge_agreement.py (claude-api skill table)
        price = {"claude-sonnet-5-5": (2.0, 10.0), "claude-haiku-5-5": (0.10, 0.50)}[a.judge_model]
        ti, to = sum(u[1] for u in usage), sum(u[2] for u in usage)
        Path(a.usage_out).write_text(json.dumps({"run": str(run), "model": a.judge_model, "calls": len(usage), "input_tokens": ti,
                                                 "output_tokens": to, "usd_real_est": ti * price[0] / 1e6 + to * price[1] / 1e6,
                                                 "time": time.strftime("%Y-%m-%d %H:%M:%S")}) + "\n")
    n = len(rows)
    for col in ("rank_of_true", "rank_of_true_lenient"):
        for k in (1, 3, 5):
            print(f"{col} recall@{k}: {sum(1 for r in rows if r[col] != '' and r[col] <= k)}/{n}")


if __name__ == "__main__":
    main()
