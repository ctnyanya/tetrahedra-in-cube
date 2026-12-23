# Unit regular tetrahedra in the smallest cube 把 n 个正四面体装进最小的立方体

**Preliminary results, search still running. 阶段性结果，搜索仍在进行。**

Pack n non-overlapping regular tetrahedra of edge length 1 (any translation and rotation) into a cube of side s; make s as small as possible.
把 n 个棱长为 1 的正四面体装进边长为 s 的立方体，可以任意平移和旋转，内部不能重叠，s 越小越好。

27 values of n between 13 and 50 improve on the best public values we know of (checked 2026-12-22).
在 n=13 到 50 里，有 27 个 n 优于我们查到的公开最好值（核对日期 2026-12-22）。

| n | previous best 原公开最好 | source 来源 | this work 本项目 | improvement 改进 | density 密度 |
|---|---|---|---|---|---|
| 14 | 1.49684 | platonic-packing | 1.4934895444 | 0.224% | 49.5% |
| 18 | 1.60258 | Friedman | 1.6023227145 | 0.016% | 51.6% |
| 19 | 1.62245 | Friedman | 1.6208908888 | 0.096% | 52.6% |
| 20 | 1.63926 | Friedman | 1.6331929377 | 0.370% | 54.1% |
| 22 | 1.67652 | platonic-packing | 1.6760403646 | 0.029% | 55.1% |
| 23 | 1.71487 | Friedman | 1.6873941134 | 1.602% | 56.4% |
| 24 | 1.72649 | Friedman | 1.7016655138 | 1.438% | 57.4% |
| 26 | 1.77297 | Friedman | 1.7597076639 | 0.748% | 56.2% |
| 28 | 1.82224 | Friedman | 1.8034554442 | 1.031% | 56.3% |
| 29 | 1.82631 | Friedman | 1.8259762011 | 0.018% | 56.1% |
| 30 | 1.84993 | Friedman | 1.8457904281 | 0.224% | 56.2% |
| 31 | 1.91877 | platonic-packing | 1.8770293676 | 2.175% | 55.2% |
| 32 | 1.91877 | platonic-packing | 1.8858057076 | 1.718% | 56.2% |
| 36 | 1.95814 | platonic-packing | 1.9527085879 | 0.277% | 57.0% |
| 37 | 1.98388 | platonic-packing | 1.9732191416 | 0.537% | 56.8% |
| 38 | 1.99819 | platonic-packing | 1.9784854736 | 0.986% | 57.8% |
| 39 | 2.01709 | platonic-packing | 2.0165045172 | 0.029% | 56.1% |
| 40 | 2.03795 | platonic-packing | 2.0252114578 | 0.625% | 56.8% |
| 41 | 2.05175 | platonic-packing | 2.0468071313 | 0.241% | 56.3% |
| 43 | 2.14786 | platonic-packing | 2.0804111016 | 3.140% | 56.3% |
| 44 | 2.16029 | platonic-packing | 2.0863796687 | 3.421% | 57.1% |
| 45 | 2.16478 | platonic-packing | 2.0971668824 | 3.123% | 57.5% |
| 46 | 2.19511 | platonic-packing | 2.1035678067 | 4.170% | 58.2% |
| 47 | 2.20532 | platonic-packing | 2.1491172631 | 2.549% | 55.8% |
| 48 | 2.22456 | platonic-packing | 2.1456763913 | 3.546% | 57.3% |
| 49 | 2.24379 | platonic-packing | 2.1751203273 | 3.060% | 56.1% |
| 50 | 2.24877 | platonic-packing | 2.1870140837 | 2.746% | 56.3% |

"Previous best" is the smaller of [Erich Friedman's Packing Center](https://erich-friedman.github.io/packing/tetincub/) and [platonic-packing](https://github.com/alejandrozu/platonic-packing), truncated to 5 decimals.
“原公开最好”取上面两个来源中较小的一个，截断到 5 位小数。

## What is and is not claimed 结论的范围

- Each s is a rigorous upper bound: the certificate gives exact rational coordinates, checked with exact arithmetic. 每个 s 都是严格的上界：证书是精确有理坐标，用精确算术检查。
- Nothing here is proved optimal. 没有证明任何一个是最优解。

## Verify 验证

Two independent checkers, no dependencies. 两个独立的验证器，不需要安装依赖。

```
python3 -I verify/verify_A.py certificates/tetincub_n48.json 2.22456   # exact fractions, checks the stored separating planes
node verify/verify_B.js certificates/tetincub_n48.json                 # BigInt, recomputes the separating axis test itself
```

Certificate format: coordinates are scaled by 2√2, so the base tetrahedron has vertices (1,1,1), (1,-1,-1), (-1,1,-1), (-1,-1,1). Vertex = c/D + R(q)·t with an integer quaternion q; the cube is [-H,H]³ and s = H/√2.
证书格式：坐标放大 2√2 倍，顶点 = c/D + R(q)·t，q 是整数四元数，立方体是 [-H,H]³，s = H/√2。

## Method 方法

GPU soft-collision compression, without symmetry and with several subgroups of the cube group, then sequential linear programming on the separating planes, plus "remove one piece from the n+1 packing and compress again". The search code in `tet/` is provided as is.
显卡上做软碰撞压缩（无对称加多种对称类型），再用线性规划精修，并反复“从 n+1 的解里拿掉一块再压紧”。`tet/` 里是搜索代码，按原样提供。

Code and search were done with Claude Opus 5.6 in Claude Code. 代码和搜索由 Claude Opus 5.6（Claude Code）完成。
