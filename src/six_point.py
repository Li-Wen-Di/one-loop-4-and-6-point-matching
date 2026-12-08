"""Six-point graph classification and canonical external-leg partitions."""

from collections import Counter, defaultdict
from itertools import groupby, permutations, product
import json

from classify import graph, bridges
from contract_offshell_amplitudes import BASE, linear


def labels_by_vertex(diagram):
    labels = defaultdict(list)
    for side in ("incoming_propagators", "outgoing_propagators"):
        for prop in diagram[side]:
            labels[prop["vertex_index"]].append(int(prop["momentum"][1:]))
    return labels


def contracted_parts(nodes, edges, labels):
    parts = {v: {v} for v in nodes}
    for a, b, field in edges:
        if field == "hh":
            group = parts[a] | parts[b]
            for v in group:
                parts[v] = group
    return tuple(sorted(tuple(sorted(i for v in group for i in labels[v]))
                        for group in {frozenset(p) for p in parts.values()}))


def topology(nodes, edges, ext):
    """Colored multigraph key, permitting only equivalent vertex permutations."""
    incident = {v: Counter(field for a, b, field in edges for end in (a, b) if end == v)
                for v in nodes}

    def signature(v):
        return ext[v], incident[v]["phi"], incident[v]["hh"]

    order = sorted(nodes, key=signature)
    blocks = [tuple(group) for _, group in groupby(order, key=signature)]
    keys = []
    for block_order in product(*(permutations(group) for group in blocks)):
        indices = {v: i for i, v in enumerate(v for group in block_order for v in group)}
        keys.append(tuple(sorted((min(indices[a], indices[b]), max(indices[a], indices[b]), t)
                                 for a, b, t in edges)))
    return tuple(signature(v) for v in order), min(keys)


def canonical_shifts(parts):
    sizes = sorted(map(len, parts))
    zero = (0,) * 6
    if sizes == [2, 4]:
        groups = [next(part for part in parts if len(part) == 2)]
    elif sizes == [2, 2, 2]:
        groups = [parts[0], parts[0] + parts[1]]
    else:
        raise ValueError(f"Unexpected six-point soft partition: {parts}")
    return [zero, *(linear("".join(
        ("+" if i <= 2 else "-") + f"K{i}" for i in group)) for group in groups)]


def record_graphs(model, dest):
    uv = model["model"] == "TwoScalarUV_UFO"
    name = "UV" if uv else "EFT"
    data = json.loads((BASE/"results"/model["model"]/"diagrams.json").read_text())
    raw = {d["diagram_index"]: d for d in data["FeynmanDiagrams"]}
    groups = defaultdict(list)
    partitions = {}
    for d in model["diagrams"]:
        g = raw[d["diagram_id"]]
        nodes, edges, ext = graph(g)
        cuts = bridges(nodes, edges)
        by_id = {p["propagator_index"]: p for p in g["remnant_propagators"]}
        cut_ids = {g["remnant_propagators"][i]["propagator_index"] for i in cuts}
        props = [(p["field"], linear(p["momentum"])) for p in d["denominators"]]
        assert all(p["field"] == by_id[p["propagator_id"]]["field"]
                   and (p["propagator_id"] in cut_ids) == (linear(p["momentum"])[-1] == 0)
                   for p in d["denominators"])
        assert not any(edges[i][2] == "phi" for i in cuts)
        a = sum(field == "hh" and bool(v[-1]) for field, v in props)
        b = sum(field == "phi" for field, v in props)
        parts = contracted_parts(nodes, edges, labels_by_vertex(g))
        if b >= 2:
            partitions[d["diagram_id"]] = parts
        groups[topology(nodes, edges, ext)].append((g, a, b, parts))

    classes = []
    for index, (key, members) in enumerate(sorted(groups.items(), key=lambda item: (len(item[0][0]), item[0])), 1):
        g, a, b, parts = members[0]
        classes.append(dict(
            id=f"{name}{index:02}", count=len(members),
            weights=dict(Counter(str(v[0]["symmetry_factor"]) for v in members)),
            diagram_ids=[v[0]["diagram_index"] for v in members],
            heavy_in_loop=a, light_in_loop=b,
            heavy_bridges=len(g["remnant_propagators"])-a-b,
            contracted_valence=sorted(map(len, parts)),
            soft_target={0: "scaleless", 1: "M^-4 tadpole", 2: "EFT bubble", 3: "EFT triangle"}[b],
            hard_target="local sextic" if a else "scaleless",
            representative=g))
    (dest/f"{name.lower()}-topologies.json").write_text(json.dumps(classes, indent=2)+"\n")
    print(f"{name}: {len(raw)} raw, {len(model['diagrams'])} retained, {len(classes)} classes", flush=True)
    return partitions
