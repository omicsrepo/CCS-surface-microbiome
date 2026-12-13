"""Reproduce Jaccard functional clustering and KEGG block completeness."""

from dataclasses import dataclass
from itertools import product
from math import fsum
from pathlib import Path
import json
import re

import numpy as np
import pandas as pd
from scipy import stats
from scipy.cluster.hierarchy import cut_tree, leaves_list, linkage
from scipy.spatial.distance import pdist, squareform
from scipy.stats import spearmanr
from sklearn.metrics import adjusted_rand_score, silhouette_samples
from threadpoolctl import threadpool_limits

INPUT = Path("data/functional")
CLUSTER = Path("results/functional/clustering")
OUT = Path("results/functional/kegg")
DEFS = INPUT / "KEGG_Module_Definitions"
SUPP = OUT / "07_Supplementary_Tables"
ROOT = "https://rest.kegg.jp"
SEED = 20261123
REGIONS = ["CCS", "Ross_Sea", "Dumont_d'Urville_Sea", "Amundsen_Sea", "Bellingshausen"]
SIZES = [7, 10, 6, 4, 3]


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def write(frame, path, index=False, **kwargs):
    path.parent.mkdir(parents=True, exist_ok=True)
    frame.to_csv(path, sep="\t", index=index, **kwargs)


def require(condition, message):
    if not condition:
        raise ValueError(message)


KS = np.arange(2, 13)
METRICS = ("Jaccard", "Euclidean")
REPLICATES = 400
SUBDIRS = {"99ANI": "02_99ANI_HQ102", "95ANI": "03_95ANI_HQ96"}


def pairwise(x, weights=None):
    """One count of intersections yields both metrics for a column bootstrap."""
    # Multiplicities are identical to explicit resampling with replacement.
    weighted = x if weights is None else x * weights
    shared = weighted @ x.T
    sizes = np.diag(shared)
    total = sizes[:, None] + sizes[None, :]
    union = total - shared
    mismatches = total - 2 * shared
    jaccard = np.divide(mismatches, union, out=np.zeros_like(union), where=union > 0)
    return {"Jaccard": jaccard, "Euclidean": np.sqrt(mismatches)}


def hierarchy(distances):
    z = linkage(squareform(distances), method="average")
    cuts = cut_tree(z, n_clusters=KS)
    if not np.array_equal([len(np.unique(col)) for col in cuts.T], KS):
        raise ValueError("Tree did not yield the requested number of clusters")
    return z, cuts


def leaf_order_labels(z, cuts):
    """Number branches by first occurrence in the plotted leaf order."""
    order = leaves_list(z)
    revised = np.empty_like(cuts)
    for j, labels in enumerate(cuts.T):
        _, first = np.unique(labels[order], return_index=True)
        mapping = np.empty(len(first), dtype=int)
        mapping[labels[order[np.sort(first)]]] = np.arange(1, len(first) + 1)
        revised[:, j] = mapping[labels]
    return revised


def summarize(partitions, distances, ids, tag, metric):
    scores, clusters, members = [], [], []
    for k, labels in zip(KS, partitions.T):
        s = silhouette_samples(distances, labels, metric="precomputed")
        counts = np.bincount(labels)[1:]
        base = dict(dataset=tag, metric=metric, k=k)
        scores.append(dict(**base, mean_silhouette=s.mean(), min_cluster_size=counts.min(),
                           max_cluster_size=counts.max(), singleton_clusters=(counts == 1).sum(),
                           clusters_with_1_to_3_MAGs=(counts <= 3).sum(),
                           size_distribution="|".join(map(str, sorted(counts, reverse=True))),
                           negative_silhouette_MAGs=(s < 0).sum()))
        for label, size in enumerate(counts, start=1):
            subset = s[labels == label]
            clusters.append(dict(**base, cluster=label, n_MAGs=size, mean_silhouette=subset.mean(),
                                 median_silhouette=np.median(subset), min_silhouette=subset.min(),
                                 negative_silhouette_MAGs=(subset < 0).sum()))
        members.extend(dict(**base, MAG_ID=mag, cluster=label, silhouette=value)
                       for mag, label, value in zip(ids, labels, s))
    return tuple(pd.DataFrame(records) for records in (scores, clusters, members))


def bootstrap(x, partitions, rng, tag):
    records = []
    p = x.shape[1]
    for rep in range(1, REPLICATES + 1):
        weights = np.bincount(rng.integers(p, size=p), minlength=p)
        for metric, distances in pairwise(x, weights).items():
            _, resampled = hierarchy(distances)
            records.extend(dict(dataset=tag, metric=metric, replicate=rep, k=k,
                                ARI=adjusted_rand_score(original, boot))
                           for k, original, boot in zip(KS, partitions[metric].T, resampled.T))

    draws = pd.DataFrame(records)
    d = draws.groupby(["dataset", "metric", "k"], sort=False)["ARI"]
    summary = d.agg(n_replicates="size", mean_ARI="mean", median_ARI="median",
                    q025_ARI=lambda a: a.quantile(.025), q975_ARI=lambda a: a.quantile(.975),
                    proportion_ARI_ge_0_75=lambda a: a.ge(.75).mean()).reset_index()
    return draws, summary


def run_dataset(out, tag, rng):
    folder = out / SUBDIRS[tag]
    matrix = read(folder / "Filtered_MAG_KO_presence_absence.tsv", index_col=0)
    x = matrix.to_numpy(dtype=np.float64)
    distances = pairwise(x)
    trees, partitions, score_frames, cluster_frames, member_frames = {}, {}, [], [], []
    for metric in METRICS:
        d = distances[metric]
        # Independent library distance check on the observed matrix.
        np.testing.assert_allclose(squareform(d), pdist(x, metric.lower()), atol=1e-12, rtol=0)
        trees[metric], cuts = hierarchy(d)
        partitions[metric] = leaf_order_labels(trees[metric], cuts)
        scores, clusters, members = summarize(partitions[metric], d, matrix.index, tag, metric)
        score_frames.append(scores)
        cluster_frames.append(clusters)
        member_frames.append(members)
        pd.DataFrame(d, index=matrix.index, columns=matrix.index).to_csv(
            folder / f"{metric}_distance_matrix.tsv", sep="\t", float_format="%.16g")
        write(pd.DataFrame(trees[metric], columns=["left_node", "right_node", "height", "n_MAGs"])
              .astype({"left_node": int, "right_node": int, "n_MAGs": int}),
              folder / f"{metric}_linkage.tsv", float_format="%.16g")
        order = leaves_list(trees[metric])
        write(pd.DataFrame({"leaf_position": np.arange(1, len(matrix) + 1), "MAG_ID": matrix.index[order]}),
              folder / f"{metric}_leaf_order.tsv")
    write(pd.concat(cluster_frames), folder / "Cluster_silhouette_and_size_by_k.tsv")
    write(pd.concat(member_frames), folder / "MAG_silhouette_and_assignment_by_k.tsv")

    draws, boot_summary = bootstrap(x, partitions, rng, tag)
    write(draws, folder / "Bootstrap_ARI_per_replicate.tsv.gz",
          compression={"method": "gzip", "mtime": 0})
    scores = pd.concat(score_frames).merge(boot_summary, on=["dataset", "metric", "k"], validate="one_to_one")
    scores["Jaccard_vs_Euclidean_ARI"] = scores.k.map({
        k: adjusted_rand_score(j, e)
        for k, j, e in zip(KS, partitions["Jaccard"].T, partitions["Euclidean"].T)
    })
    return matrix, distances, partitions, scores


# Scoring scope is based on the official titles and biological conversions.
CANDIDATES = [
    ("Carbon", "TCA cycle", "M00009", "TCA cycle", "Full citrate cycle"),
    ("Carbon", "TCA cycle", "M00010", "TCA cycle, first oxidation", "First carbon-oxidation segment of M00009"),
    ("Carbon", "TCA cycle", "M00011", "TCA cycle, second oxidation", "Second carbon-oxidation segment of M00009"),
    ("Carbon", "Glyoxylate cycle", "M00012", "Glyoxylate cycle", "Full KEGG glyoxylate cycle"),
    ("Carbon", "Calvin cycle", "M00165", "Calvin cycle", "Full reductive pentose phosphate cycle"),
    ("Carbon", "GABA shunt", "M00027", "GABA shunt", "Glutamate-to-succinate shunt"),
    ("Carbon", "Acetate formation", "M00579", "Acetate formation (Pta-AckA)", "Specific acetyl-CoA-to-acetate route"),
    ("Nitrogen", "Nitrification", "M00528", "Nitrification to nitrite", "Ammonia oxidation through nitrite"),
    ("Nitrogen", "Nitrification", "M00804", "Complete nitrification (comammox)", "Ammonia-to-nitrate comammox module"),
    ("Nitrogen", "Denitrification", "M00529", "Denitrification", "Nitrate-to-dinitrogen route"),
    ("Nitrogen", "DNRA", "M00530", "DNRA", "Dissimilatory nitrate-to-ammonia route"),
    ("Nitrogen", "Assimilatory nitrate reduction", "M00531", "Assimilatory nitrate reduction", "Nitrate-to-ammonia reduction"),
    ("Nitrogen", "Nitrogen fixation", "M00175", "Nitrogen fixation", "Dinitrogen-to-ammonia reaction"),
    ("Sulfur", "Assimilatory sulfate reduction", "M00176", "Assimilatory sulfate reduction", "Sulfate-to-sulfide assimilation route"),
    ("Sulfur", "Sox system", "M00595", "Sox system", "Thiosulfate-to-sulfate oxidation by Sox"),
    ("Sulfur", "Dissimilatory sulfur metabolism", "M00596", "Dissimilatory sulfate reduction", "Sulfate-to-sulfide dissimilatory reduction"),
    ("Sulfur", "Dissimilatory sulfur metabolism", "M00986", "Elemental sulfur reduction", "Elemental sulfur-to-sulfide reduction"),
    ("Sulfur", "Dissimilatory sulfur metabolism", "M00984", "Tetrathionate (S4I) pathway", "Specific thiosulfate oxidation route in KEGG sulfur metabolism"),
    ("Sulfur", "Dissimilatory sulfur metabolism", "M00985", "Sulfide oxidation", "Specific sulfide-to-sulfur oxidation complex"),
]

class DefinitionError(ValueError):
    pass


@dataclass(frozen=True)
class Node:
    op: str
    children: tuple = ()
    ko: str = ""

    def alternatives(self):
        """Return a Boolean normal form. Each set is a sufficient required KO combination."""
        if self.op == "ko":
            return (frozenset([self.ko]),)
        if self.op == "optional":
            return (frozenset(),)
        options = [child.alternatives() for child in self.children]
        if self.op == "or":
            return tuple(dict.fromkeys(option for branch in options for option in branch))
        return tuple(dict.fromkeys(frozenset.union(*terms) for terms in product(*options)))

    def is_satisfied(self, present):
        if self.op == "ko":
            return self.ko in present
        if self.op == "optional":
            return True
        matches = (child.is_satisfied(present) for child in self.children)
        return any(matches) if self.op == "or" else all(matches)

    def as_json(self):
        if self.op == "ko":
            return {"KO": self.ko}
        return {self.op: [child.as_json() for child in self.children]}


def split_top(expression, operator):
    parts = []
    depth = start = 0
    for i, char in enumerate(expression):
        if char == "(":
            depth += 1
        elif char == ")":
            depth -= 1
            if depth < 0:
                raise DefinitionError(f"Unbalanced parentheses: {expression}")
        elif char == operator and depth == 0:
            parts.append(expression[start:i])
            start = i + 1
    if depth:
        raise DefinitionError(f"Unbalanced parentheses: {expression}")
    return parts + [expression[start:]]


def chain_parts(expression):
    """Split a complex at top-level + and - and keep each connector."""
    terms = []
    connector = "+"
    depth = start = 0
    for i, char in enumerate(expression):
        if char == "(":
            depth += 1
        elif char == ")":
            depth -= 1
        elif char in "+-" and depth == 0 and i:
            terms.append((connector, expression[start:i]))
            connector, start = char, i + 1
    return terms + [(connector, expression[start:])]


def parse_expression(expression):
    if re.fullmatch(r"K\d{5}", expression):
        return Node("ko", ko=expression)
    for token, kind in [(",", "or"), (" ", "and")]:
        terms = split_top(expression, token)
        if len(terms) > 1:
            return Node(kind, tuple(parse_expression(term) for term in terms))
    parts = chain_parts(expression)
    if len(parts) > 1:
        children = []
        for connector, term in parts:
            node = parse_expression(term)
            children.append(Node("optional", (node,)) if connector == "-" else node)
        return Node("and", tuple(children))
    if expression.startswith("-"):
        return Node("optional", (parse_expression(expression[1:]),))
    if expression.startswith("(") and expression.endswith(")"):
        return parse_expression(expression[1:-1])
    raise DefinitionError(f"Unsupported KEGG term: {expression!r}")


def parse_definition(definition):
    expression = re.sub(r"\s+", " ", definition.strip())
    if not re.fullmatch(r"(?:K\d{5}|[ ,()+-])+", expression) or "--" in expression:
        raise DefinitionError(f"Unsupported token in definition: {definition}")
    blocks = [(block, parse_expression(block)) for block in split_top(expression, " ")]
    required = []
    for raw, tree in blocks:
        choices = tree.alternatives()
        if frozenset() in choices:
            if tree.op != "optional":
                raise DefinitionError(f"Required block can be satisfied without a required KO: {raw}")
        else:
            required.append((raw, tree))
    if not required:
        raise DefinitionError("No required functional blocks")
    return blocks, required


def extract_header(path):
    fields = {}
    key = None
    for line in path.read_text().splitlines():
        if line[:12].strip():
            key = line[:12].strip()
            fields[key] = line[12:]
        else:
            fields[key] += "\n" + line[12:]
    return fields


def all_optional(node):
    if node.op == "optional":
        return set(re.findall(r"K\d{5}", json.dumps(node.as_json())))
    return set().union(*(all_optional(child) for child in node.children))


def prepare():
    date = (DEFS / "retrieval_date.txt").read_text().strip()
    release_file = (DEFS / "info_module.txt").read_text()
    release = re.search(r"Last update (\S+)", release_file).group(1).replace("/", "-")
    listing = dict(line.split("\t", 1) for line in (DEFS / "list_module.txt").read_text().splitlines() if line)
    fields = {module_id: extract_header(DEFS / f"{module_id}.rest.txt") for _, _, module_id, _, _ in CANDIDATES}
    for module_id, row in fields.items():
        require(row["ENTRY"].split()[0] == module_id and row["NAME"] == listing[module_id],
                f"Official KEGG header/list mismatch for {module_id}")

    definitions, block_rows = [], []
    parsed = {}
    for category, candidate, module_id, label, scope in CANDIDATES:
        official = fields[module_id]
        source = f"{ROOT}/get/{module_id}"
        base = dict(Category=category, Candidate=candidate, Module_ID=module_id, Official_name=official["NAME"],
                    Scope=scope, Source=source)
        blocks, required = parse_definition(official["DEFINITION"])
        parsed[module_id] = required
        required_count = 0
        for block_order, (raw, node) in enumerate(blocks, 1):
            choices = node.alternatives()
            optional = sorted(all_optional(node))
            is_required = frozenset() not in choices
            required_count += is_required
            mandatory = frozenset.intersection(*choices)
            alternatives = sorted(set().union(*choices) - mandatory)
            block_rows.append(dict(Module_ID=module_id, Block_order=block_order,
                                   Required_block_number=required_count if is_required else "",
                                   Definition_block=raw, Required=is_required,
                                   KOs_in_all_acceptable_combinations=" ".join(sorted(mandatory)),
                                   Alternative_KOs=" ".join(alternatives), Optional_KOs=" ".join(optional),
                                   Acceptable_KO_combinations=" OR ".join(" + ".join(sorted(option)) for option in choices if option),
                                   Parsed_logic_JSON=json.dumps(node.as_json(), separators=(",", ":"))))
        definitions.append(dict(base, Figure_label=label, KEGG_class=official["CLASS"],
                                Official_definition=official["DEFINITION"],
                                Required_block_count=len(required),
                                Required_KO_blocks=" | ".join(block for block, _ in required),
                                Optional_KOs=" ".join(sorted(set().union(*(all_optional(node) for _, node in blocks)))),
                                Retrieval_date=date, KEGG_MODULE_last_update=release,
                                Raw_definition_file=f"{module_id}.rest.txt"))
    write(pd.DataFrame(block_rows), SUPP / "Parsed_required_blocks.tsv")
    table = pd.DataFrame(definitions)
    write(table, SUPP / "KEGG_Module_definitions_and_IDs.tsv")
    require(len(parsed) > 0, "No candidate KEGG module could be scored")
    return table, parsed


FOLDERS = {99: "03_99ANI_HQ102", 95: "04_95ANI_HQ96"}
STATES = ["No evidence", "Incomplete", "Complete"]
ALPHA = .05


def adjust(pvalues, method):
    values = np.asarray(pvalues)
    if not len(values):
        return values
    order = np.argsort(values)
    ranked = values[order]
    n = len(values)
    if method == "BH":
        adjusted = np.minimum.accumulate((ranked * n / np.arange(1, n + 1))[::-1])[::-1]
    else:
        require(method == "Holm", f"Unknown correction: {method}")
        adjusted = np.maximum.accumulate(ranked * np.arange(n, 0, -1))
    result = np.empty(n)
    result[order] = np.clip(adjusted, 0, 1)
    return result


def prevalence(completeness, group_fields):
    result = completeness.groupby(group_fields, observed=True, sort=False).agg(
        N_MAGs=("MAG_ID", "size"),
        Complete_MAGs=("Status_code", lambda x: x.eq(2).sum()),
        Incomplete_MAGs=("Status_code", lambda x: x.eq(1).sum()),
        No_evidence_MAGs=("Status_code", lambda x: x.eq(0).sum()),
        Mean_completeness_fraction=("Completeness_fraction", "mean"),
    ).reset_index()
    result["Complete_MAG_percent"] = 100 * result.Complete_MAGs / result.N_MAGs
    return result


def score(ani, matrix, definitions, parser, taxonomy):
    folder = OUT / FOLDERS[ani]
    tag = f"{ani}ANI_HQ{len(matrix)}"
    present = {mag: set(row.index[row]) for mag, row in matrix.iterrows()}
    annotations = taxonomy.loc[matrix.index]
    tables = []
    for definition in definitions.itertuples(index=False):
        module_id = definition.Module_ID
        blocks = parser[module_id]
        rows = []
        for mag, kos in present.items():
            satisfied = []
            for i, (_, tree) in enumerate(blocks, 1):
                result = tree.is_satisfied(kos)
                require(result == any(combo <= kos for combo in tree.alternatives()),
                        f"Recursive and enumerated logic disagree in {mag}, {module_id}, block {i}")
                if result:
                    satisfied.append(i)
            status = 2 if len(satisfied) == len(blocks) else int(bool(satisfied))
            rows.append((mag, len(satisfied), ",".join(map(str, satisfied)), status))
        part = pd.DataFrame(rows, columns=["MAG_ID", "Satisfied_required_blocks", "Satisfied_block_numbers", "Status_code"])
        part["Module_ID"] = module_id
        part["Required_blocks"] = len(blocks)
        part["Completeness_fraction"] = part.Satisfied_required_blocks / len(blocks)
        part["Module_status"] = part.Status_code.map(dict(enumerate(STATES)))
        tables.append(part)
    completeness = pd.concat(tables, ignore_index=True).merge(annotations.reset_index(), on="MAG_ID", validate="many_to_one")
    completeness["GTDB_phylum"] = completeness.classification.str.extract(r";p__([^;]+)", expand=False)
    completeness = completeness.merge(definitions[["Module_ID", "Official_name", "Category"]], on="Module_ID",
                                      validate="many_to_one")
    completeness = completeness[["MAG_ID", "Module_ID", "Official_name", "Category", "GTDB_phylum", "GTDB_class",
                                 "classification", "Required_blocks", "Satisfied_required_blocks",
                                 "Satisfied_block_numbers", "Completeness_fraction", "Module_status", "Status_code"]]
    module_ids = definitions.Module_ID.tolist()
    codes = completeness.pivot(index="MAG_ID", columns="Module_ID", values="Status_code").loc[matrix.index, module_ids]
    fraction = completeness.pivot(index="MAG_ID", columns="Module_ID", values="Completeness_fraction").loc[matrix.index, module_ids]
    require(len(completeness) == len(matrix) * len(definitions), "Missing MAG-by-module scores")
    if {"M00009", "M00010", "M00011"}.issubset(codes):
        require(codes.M00009.eq(2).equals(codes.M00010.eq(2) & codes.M00011.eq(2)),
                "TCA full-cycle scores disagree with the official oxidation segments")
    score_file = folder / f"{3 if ani == 99 else 4:02d}_MAG_module_completeness_{tag}.tsv"
    write(completeness.drop(columns="Status_code").rename(columns={"classification": "GTDB_classification"}),
          score_file)
    write(codes.replace(dict(enumerate(STATES))), folder / f"{5 if ani == 99 else 6:02d}_MAG_module_status_{tag}.tsv",
          index=True)
    summary = prevalence(completeness, ["Module_ID", "Official_name", "Category"])
    tax = prevalence(completeness, ["Module_ID", "GTDB_phylum", "GTDB_class"])
    tax_file = folder / f"Module_prevalence_by_GTDB_{ani}ANI.tsv"
    write(tax, tax_file)
    summary["Complete_carrier_GTDB_counts"] = summary.Module_ID.map(
        tax.loc[tax.Complete_MAGs.gt(0)].groupby("Module_ID").apply(
            lambda x: " | ".join(f"{row.GTDB_class}: {row.Complete_MAGs}" for row in x.itertuples())
        )).fillna("")
    prev_file = folder / f"{7 if ani == 99 else 8:02d}_Module_prevalence_{ani}ANI.tsv"
    write(summary, prev_file)
    return codes, fraction, completeness, summary


def integrate(ani, codes, cover, meta, taxonomy):
    hq = len(codes)
    folder = OUT / FOLDERS[ani]
    require(cover.index.equals(codes.index) and cover.columns.tolist() == meta.CoverM_SampleID.tolist(),
            f"{ani}ANI CoverM joins differ after audit")
    samples = cover.T.set_axis(meta.SampleID, axis=0)
    samples.index.name = "SampleID"
    complete = codes.eq(2)
    potential = samples @ complete.astype(int)
    records = []
    for module_id in complete:
        carriers = complete.index[complete[module_id]]
        # Independently reproduce each module total by summing the original carrier percentages.
        np.testing.assert_allclose(potential[module_id], [fsum(row) for row in samples[carriers].to_numpy()],
                                   atol=1e-12, rtol=0)
        if len(carriers):
            part = samples[carriers].melt(ignore_index=False, var_name="MAG_ID",
                                          value_name="CoverM_contribution_percent").reset_index()
            part["Module_ID"] = module_id
            records.append(part)
    require((potential.le(samples.sum(axis=1) + 1e-12, axis=0)).to_numpy().all(), "Potential exceeds HQ total")
    p_file = folder / f"{9 if ani == 99 else 10:02d}_Sample_module_potential_{ani}ANI_HQ{hq}.tsv"
    write(potential, p_file, index=True)
    contribution = pd.concat(records, ignore_index=True) if records else pd.DataFrame(
        columns=["SampleID", "MAG_ID", "CoverM_contribution_percent", "Module_ID"])
    contribution = contribution.merge(meta[["SampleID", "Region", "Source"]], on="SampleID", validate="many_to_one")
    contribution["GTDB_class"] = contribution.MAG_ID.map(taxonomy.GTDB_class)
    fields = ["SampleID", "Region", "Source", "Module_ID", "MAG_ID", "GTDB_class", "CoverM_contribution_percent"]
    write(contribution[fields], SUPP / f"MAG_module_contribution_{ani}ANI.tsv")
    return potential


def regional_tests(ani, potentials, meta, definitions):
    region = meta.set_index("SampleID").loc[potentials.index, "Region"]
    grouped = [potentials.loc[region.eq(group)] for group in REGIONS]
    require([len(group) for group in grouped] == SIZES, "Invalid regional sample counts")
    ccs, reference = grouped[0], potentials.loc[region.ne("CCS")]
    tests = []
    for module in potentials:
        a, b = ccs[module], reference[module]
        median_a, median_b = a.median(), b.median()
        difference = median_a - median_b
        invariant = potentials[module].nunique() == 1
        test = stats.mannwhitneyu(a, b, alternative="two-sided", method="asymptotic", use_continuity=True)
        delta = 2 * test.statistic / (len(a) * len(b)) - 1
        global_test = (0, 1) if invariant else stats.kruskal(*(group[module] for group in grouped))
        result = dict(Module_ID=module, CCS_n=len(a), Reference_n=len(b), CCS_median_percent=median_a,
                      Reference_median_percent=median_b, CCS_minus_reference_median_pp=difference,
                      Rank_biserial_CCS_vs_reference=delta, Mann_Whitney_U=test.statistic,
                      Wilcoxon_P=1.0 if invariant else test.pvalue, Median_direction=direction(difference),
                      Rank_direction=direction(delta), Constant_across_samples=invariant,
                      Kruskal_Wallis_H=global_test[0], Kruskal_Wallis_P=global_test[1])
        result.update({f"Median_percent_{r}": g[module].median() for r, g in zip(REGIONS, grouped)})
        tests.append(result)
    table = pd.DataFrame(tests)
    table["Wilcoxon_BH_q"] = adjust(table.Wilcoxon_P, "BH")
    table["Kruskal_Wallis_BH_q"] = adjust(table.Kruskal_Wallis_P, "BH")
    table["Wilcoxon_BH_significant"] = table.Wilcoxon_BH_q.lt(ALPHA)
    table["Kruskal_Wallis_BH_significant"] = table.Kruskal_Wallis_BH_q.lt(ALPHA)
    table = definitions[["Module_ID", "Official_name", "Category"]].merge(table, on="Module_ID", validate="one_to_one")
    write(table, SUPP / f"Regional_module_statistics_{ani}ANI.tsv")
    return table


def direction(value):
    return "CCS higher" if value > 0 else "Reference higher" if value < 0 else "Tie"


def compare(results, definitions):
    folder = OUT / "05_ANI_Comparison"
    a, b = results[99], results[95]
    shared = a["codes"].index.intersection(b["codes"].index)
    changes = []
    rows = []
    for module in definitions.Module_ID:
        p99, p95 = [result["potential"][module] for result in (a, b)]
        paired = pd.DataFrame({"Potential_99ANI_percent": p99, "Potential_95ANI_percent": p95})
        paired["Difference_95ANI_minus_99ANI_pp"] = p95 - p99
        paired["Module_ID"] = module
        changes.append(paired.reset_index())
        prev99, prev95 = [result["prevalence"].set_index("Module_ID").loc[module] for result in (a, b)]
        s99, s95 = [result["stats"].set_index("Module_ID").loc[module] for result in (a, b)]
        same_shared = a["codes"].loc[shared, module].eq(b["codes"].loc[shared, module]).sum()
        correlation = stats.spearmanr(p99, p95).statistic if min(p99.nunique(), p95.nunique()) > 1 else np.nan
        rows.append(dict(Module_ID=module, Complete_MAGs_99ANI=prev99.Complete_MAGs, Complete_MAGs_95ANI=prev95.Complete_MAGs,
                         Complete_MAG_percent_99ANI=prev99.Complete_MAG_percent,
                         Complete_MAG_percent_95ANI=prev95.Complete_MAG_percent,
                         Mean_completeness_99ANI=prev99.Mean_completeness_fraction,
                         Mean_completeness_95ANI=prev95.Mean_completeness_fraction,
                         Shared_MAGs=len(shared), Shared_MAGs_with_matching_status=same_shared,
                         Shared_MAGs_with_matching_fraction=a["fraction"].loc[shared, module].eq(
                             b["fraction"].loc[shared, module]).sum(),
                         Median_paired_95ANI_minus_99ANI_pp=(p95-p99).median(),
                         Mean_absolute_paired_difference_pp=(p95-p99).abs().mean(),
                         Max_absolute_paired_difference_pp=(p95-p99).abs().max(),
                         Paired_sample_Spearman_rho=correlation,
                         Median_difference_99ANI_pp=s99.CCS_minus_reference_median_pp,
                         Median_difference_95ANI_pp=s95.CCS_minus_reference_median_pp,
                         Median_direction_99ANI=s99.Median_direction, Median_direction_95ANI=s95.Median_direction,
                         Median_direction_agrees=s99.Median_direction == s95.Median_direction,
                         Rank_biserial_99ANI=s99.Rank_biserial_CCS_vs_reference,
                         Rank_biserial_95ANI=s95.Rank_biserial_CCS_vs_reference,
                         Rank_direction_agrees=s99.Rank_direction == s95.Rank_direction,
                         Wilcoxon_BH_q_99ANI=s99.Wilcoxon_BH_q, Wilcoxon_BH_q_95ANI=s95.Wilcoxon_BH_q,
                         Wilcoxon_significance_agrees=s99.Wilcoxon_BH_significant == s95.Wilcoxon_BH_significant,
                         Five_region_BH_q_99ANI=s99.Kruskal_Wallis_BH_q,
                         Five_region_BH_q_95ANI=s95.Kruskal_Wallis_BH_q,
                         Five_region_significance_agrees=s99.Kruskal_Wallis_BH_significant == s95.Kruskal_Wallis_BH_significant))
    table = definitions[["Module_ID", "Official_name", "Category"]].merge(pd.DataFrame(rows), on="Module_ID")
    path = folder / "ANI_sensitivity_comparison.tsv"
    write(table, path)
    write(pd.concat(changes, ignore_index=True), folder / "Paired_sample_module_potential.tsv")
    mags = pd.DataFrame({"Shared_MAG_ID": shared})
    write(mags, folder / "Shared_MAG_IDs.tsv")
    status99 = a["codes"].loc[shared].replace(dict(enumerate(STATES))).stack().rename("Status_99ANI")
    status95 = b["codes"].loc[shared].replace(dict(enumerate(STATES))).stack().rename("Status_95ANI")
    matched = pd.concat([status99, status95], axis=1).reset_index()
    write(matched, folder / "Shared_MAG_module_status.tsv")
    return table


def run(meta, taxonomy, catalogues, definitions, parsed):
    results = {}
    for ani in (99, 95):
        codes, fraction, long, summary = score(ani, catalogues[ani][0], definitions, parsed, taxonomy)
        results[ani] = dict(codes=codes, fraction=fraction, completeness=long, prevalence=summary)
    for ani in (99, 95):
        results[ani]["potential"] = integrate(ani, results[ani]["codes"], catalogues[ani][1], meta, taxonomy)
    for ani in (99, 95):
        results[ani]["stats"] = regional_tests(ani, results[ani]["potential"], meta, definitions)
    return results, compare(results, definitions)


def binary_profiles(ani):
    raw = read(INPUT / f"{ani}ANI/05_MAG_KO_presence_absence.tsv", index_col=0)
    return raw.gt(0)


def run_clustering():
    scores = []
    seeds = np.random.SeedSequence(SEED).spawn(len(SUBDIRS))
    with threadpool_limits(limits=1, user_api="blas"):
        for ani, (tag, subdir), seed in zip((99, 95), SUBDIRS.items(), seeds):
            matrix = binary_profiles(ani)
            prevalence = matrix.sum(axis=0)
            # Preserve the original 3/150 prevalence threshold and remove invariant KOs.
            keep = (prevalence * 150 >= 3 * len(matrix)) & (prevalence < len(matrix))
            write(matrix.loc[:, keep].astype(int), CLUSTER / subdir / "Filtered_MAG_KO_presence_absence.tsv", index=True)
            scores.append(run_dataset(CLUSTER, tag, np.random.default_rng(seed))[3])
    write(pd.concat(scores), CLUSTER / "13_Cluster_number_comparison.tsv")


def run_kegg():
    meta = read(INPUT / "sample_matching.tsv")
    taxa = read(INPUT / "MAG_taxonomy_audit.tsv")
    taxonomy = taxa.drop_duplicates("MAG_ID").set_index("MAG_ID").rename(columns={"Class": "GTDB_class"})
    catalogues = {}
    for ani, matrix_file in ((99, "01_KO_matrix_99ANI_HQ102.tsv"), (95, "02_KO_matrix_95ANI_HQ96.tsv")):
        matrix = read(INPUT / f"{ani}ANI" / matrix_file, index_col=0).gt(0)
        cover_file = (Path("data/iCAMP/02_MAG_relative_abundance_percent.tsv") if ani == 99
                      else INPUT / "95ANI_02_MAG_relative_abundance_percent.tsv")
        cover = read(cover_file, index_col=0).loc[matrix.index, meta.CoverM_SampleID]
        catalogues[ani] = matrix, cover
    definitions, parsed = prepare()
    run(meta, taxonomy, catalogues, definitions, parsed)


if __name__ == "__main__":
    run_clustering()
    run_kegg()
