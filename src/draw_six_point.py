"""Emit editable TikZ panels from the retained representative multigraphs."""

import argparse
from collections import defaultdict
import json
from math import cos, pi, sin
from pathlib import Path

from classify import bridges, graph


PREAMBLE = r"""
\documentclass[multi=tikzpicture,border=3pt]{standalone}
\usepackage{tikz}
\tikzset{
  H/.style={line width=.66pt},
  L/.style={line width=.6pt,dash pattern=on 2.35pt off 1.55pt},
  vtx/.style={circle,fill=black,inner sep=1.15pt},
}
\begin{document}
"""


def placement(diagram):
    vertices, edges, ext = graph(diagram)
    bridge_ids = set(bridges(vertices, edges))
    cycle = [e for i, e in enumerate(edges) if i not in bridge_ids]
    neighbors = defaultdict(list)
    branches = defaultdict(list)
    for i, (a, b, field) in enumerate(edges):
        if i in bridge_ids:
            branches[a].append(b)
            branches[b].append(a)
        else:
            neighbors[a].append(b)
            neighbors[b].append(a)
    start = min(neighbors)
    order = [start]
    while True:
        options = sorted(set(neighbors[order[-1]])-set(order))
        if not options:
            break
        order.append(options[0])
    assert set(order) == set(neighbors)
    n = len(order)
    tails = []
    positions = {}

    def advance(origin, angle, length):
        return origin[0]+length*cos(angle), origin[1]+length*sin(angle)

    def rays(v, center, theta, half_width, parent=None):
        children = sorted(set(branches[v])-{parent})
        slots = children + [None]*ext[v]
        if len(slots) > 2:
            slots = slots[1:2] + slots[:1] + slots[2:]
        if len(children) == 1 and len(slots) == 3:
            slots = [None, children[0], None]
        for i, child in enumerate(slots):
            angle = theta if len(slots) == 1 else theta + half_width*(2*i/(len(slots)-1)-1)
            if child is None:
                tails.append((center, advance(center, angle, .55)))
            else:
                position = advance(center, angle, .59)
                positions[child] = position
                rays(child, position, angle, min(.52, half_width*.68), parent=v)

    edges_drawn = []
    for i, v in enumerate(order):
        if n == 1:
            theta, center, half_width = -pi/2, (0, 0), .83
        else:
            theta = (pi if n == 2 else pi/2) + 2*pi*i/n
            center = advance((0, 0), theta, .55 if n == 2 else .59 if n == 3 else .69)
            half_width = min(.60, .76*pi/n)
        positions[v] = center
        rays(v, center, theta, half_width)
    for a, b, field in edges:
        style = "H" if field == "hh" else "L"
        if a == b:
            edges_drawn.append((positions[a], positions[b], style, "tadpole"))
        elif len(cycle) == 2 and a in order and b in order:
            a, b = sorted((a, b), key=lambda v: positions[v][0])
            shape = "bend left=36" if not any(e[-1]=="bend left=36" for e in edges_drawn) else "bend right=36"
            edges_drawn.append((positions[a], positions[b], style, shape))
        else:
            edges_drawn.append((positions[a], positions[b], style, "straight"))
    edges_drawn += [(a, b, "L", "straight") for a, b in tails]
    return positions, edges_drawn


def panel(diagram, x, y, label):
    points, edges = placement(diagram)
    all_x = [v[0] for a, b, _, _ in edges for v in (a,b)]
    all_y = [v[1] for a, b, _, _ in edges for v in (a,b)]
    if any(shape == "tadpole" for _, _, _, shape in edges):
        all_y.append(.85)
    if any(shape == "bend left=36" for _, _, _, shape in edges):
        all_y += [-.4, .4]
    width, height = max(all_x)-min(all_x), max(all_y)-min(all_y)
    multiplier = min(1.45, 3.35/max(.10,width), 2.14/max(.10,height))
    cx = (max(all_x)+min(all_x))/2
    cy = (max(all_y)+min(all_y))/2

    def point(v):
        return f"({(v[0]-cx)*multiplier:.3f},{(v[1]-cy)*multiplier:.3f})"

    lines = [rf"\begin{{scope}}[shift={{({x:.3f},{y:.3f})}}]"]
    for a,b,style,shape in edges:
        if shape == "tadpole":
            lines.append(rf"\draw[{style}] {point(a)} .. controls "
                         + point((a[0]-.8,a[1]+1.16)) + " and "
                         + point((a[0]+.8,a[1]+1.16)) + " .. " + point(a) + ";")
        elif shape == "straight":
            lines.append(rf"\draw[{style}] {point(a)} -- {point(b)};")
        else:
            lines.append(rf"\draw[{style}] {point(a)} to[{shape}] {point(b)};")
    lines.extend(rf"\node[vtx] at {point(v)} {{}};" for v in points.values())
    lines.append(rf"\node[font=\small] at (0,-1.37) {{{label}}};")
    lines.append(r"\end{scope}")
    return "\n".join(lines)


def make_figures(source, output):
    output.mkdir(parents=True, exist_ok=True)
    uv = json.loads((source/"uv-topologies.json").read_text())
    eft = json.loads((source/"eft-topologies.json").read_text())
    pages = []
    for offset in range(0, len(uv), 16):
        panels = [r"\begin{tikzpicture}[x=1cm,y=1cm]",
                  r"\path[use as bounding box] (-2.12,-11.32) rectangle (14.72,1.26);"]
        for i, row in enumerate(uv[offset:offset+16]):
            label = f"{row['id']}" + r"\quad $" + str(row["count"]) + "$"
            panels.append(panel(row["representative"], 4.2*(i%4), -3.22*(i//4), label))
        panels.append(r"\end{tikzpicture}")
        pages.append("\n".join(panels))
    (output/"uv-six-point.tex").write_text(PREAMBLE + "\n".join(pages) + "\n\\end{document}\n")
    panels = [r"\begin{tikzpicture}[x=1cm,y=1cm]",
              r"\path[use as bounding box] (-2.1,-1.65) rectangle (10.5,1.20);"]
    for i,row in enumerate(eft):
        label = row["id"] + r"\quad $" + str(row["count"]) + "$"
        panels.append(panel(row["representative"], 4.2*i, 0, label))
    # The local tree vertex has no loop and is displayed using evenly spaced external rays.
    local_panel = [r"\begin{scope}[shift={(8.4,0)}]"]
    for theta in range(0,360,60):
        local_panel.append(rf"\draw[L] (0,0) -- ({theta}:1.02);")
    local_panel += [r"\node[vtx] at (0,0) {};",
                    r"\node[font=\small] at (0,-1.37) {$-hC_{6,G}^{(1)}/M^2$};",
                    r"\end{scope}"]
    panels.extend(local_panel)
    panels.append(r"\end{tikzpicture}")
    (output/"eft-six-point.tex").write_text(PREAMBLE + "\n".join(panels) + "\n\\end{document}\n")
    mapping = {r["soft_target"]: r["id"] for r in eft}
    lines = ["# 六点 UV 与 EFT 拓扑对应", "",
             r"实线为重场，虚线为轻场。图注中的数字 \(N\) 是外腿标记数。"
             r"对称因子 \(S\) 是每张带标号图的乘法权重。", "",
             r"| UV 类 | \(N\) | \(S\) | 圈内重线 | 圈内轻线 | 重桥 | 软区对应 | 硬区对应 |",
             "|---|---:|---:|---:|---:|---:|---|---|"]
    aliases = {"scaleless":"无标度", "M^-4 tadpole":"轻 tadpole（超阶）",
               "local sextic":"局域六点顶点"}
    for row in uv:
        weights = row["weights"]
        assert len(weights) == 1
        soft = row["soft_target"]
        hard = row["hard_target"]
        lines.append(f"| {row['id']} | {row['count']} | {next(iter(weights))} | {row['heavy_in_loop']} | "
                     f"{row['light_in_loop']} | {row['heavy_bridges']} | {mapping.get(soft, aliases.get(soft, soft))} | "
                     f"{aliases[hard]} |")
    lines.extend(["", "EFT01 为一个四点顶点和一个六点顶点构成的泡图，"
                  r"有 15 种标记和对称因子 \(1/2\)。EFT02 为三个四点顶点构成的三角图，"
                  r"有 15 种标记和对称因子 \(1\)。允许一次导数四点插入。三角图的导数分子消去轻传播子后，"
                  "也会给出泡图主积分。", "",
                  r"局域六点顶点是硬区匹配的 EFT 树级表示，圈阶归入 \(hC_{6,G}^{(1)}\)。", ""])
    (output.parent/"六点拓扑对应表.md").write_text("\n".join(lines))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("input", type=Path)
    parser.add_argument("output", type=Path)
    args = parser.parse_args()
    make_figures(args.input, args.output)
