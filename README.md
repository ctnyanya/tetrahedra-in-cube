# Unit regular tetrahedra in the smallest cube 把 n 个正四面体装进最小的立方体

**Search paused on 2026-12-23, not converged: 12 of the 38 values of n still improved by more than 0.01% in the last full round, so smaller cubes very likely exist. 搜索已于 2026-12-23 暂停，还没有收敛：最后一整轮里，38 个 n 中仍有 12 个改进超过万分之一，所以很可能还有更小的立方体。**

Pack n non-overlapping regular tetrahedra of edge length 1 (any translation and rotation) into a cube of side s; make s as small as possible.
把 n 个棱长为 1 的正四面体装进边长为 s 的立方体，可以任意平移和旋转，内部不能重叠，s 越小越好。

**Update, 2026-12-23 22:10 (UTC+8): none of these values is a record any more.** Rodrigo Siboldi's values on Erich Friedman's page (last modified 2026-12-23 21:48 UTC+8) are smaller than ours for every n listed here, by 0.13% to 1.81%. The certificates remain valid upper bounds with exact coordinates. The table below compares with the best public values we knew at 20:35 that day, before that update.
**2026-12-23 22:10 更新：这里的数值都不再是纪录。** Erich Friedman 页面当天 21:48 更新后，Rodrigo Siboldi 在下表每一个 n 上都比我们小 0.13% 到 1.81%。这些证书仍是有效的上界，带精确坐标。下表比较的是当天 20:35、那次更新之前的公开最好值。

| n | previous best 原公开最好 | source 来源 | this work 本项目 | improvement 改进 | density 密度 |
|---|---|---|---|---|---|
| 21 | 1.65364 | Friedman | 1.6519487340 | 0.102% | 54.9% |
| 23 | 1.71487 | Friedman | 1.6871457088 | 1.617% | 56.4% |
| 31 | 1.91877 | platonic-packing | 1.8739816260 | 2.334% | 55.5% |
| 32 | 1.91877 | platonic-packing | 1.8841970328 | 1.802% | 56.4% |
| 33 | 1.92036 | platonic-packing | 1.9028870036 | 0.910% | 56.4% |
| 34 | 1.92534 | platonic-packing | 1.9171474983 | 0.426% | 56.9% |
| 35 | 1.93977 | platonic-packing | 1.9352278627 | 0.234% | 56.9% |
| 36 | 1.95814 | platonic-packing | 1.9491989741 | 0.457% | 57.3% |
| 37 | 1.98388 | platonic-packing | 1.9651281439 | 0.945% | 57.5% |
| 38 | 1.99819 | platonic-packing | 1.9784490343 | 0.988% | 57.8% |
| 39 | 2.01709 | platonic-packing | 2.0025609690 | 0.720% | 57.2% |
| 40 | 2.03795 | platonic-packing | 2.0163656890 | 1.059% | 57.5% |
| 41 | 2.05175 | platonic-packing | 2.0411437169 | 0.517% | 56.8% |
| 42 | 2.07112 | platonic-packing | 2.0679710840 | 0.152% | 56.0% |
| 43 | 2.14786 | platonic-packing | 2.0755179806 | 3.368% | 56.7% |
| 44 | 2.16029 | platonic-packing | 2.0849374082 | 3.488% | 57.2% |
| 45 | 2.16478 | platonic-packing | 2.0947457657 | 3.235% | 57.7% |
| 46 | 2.19511 | platonic-packing | 2.1035678067 | 4.170% | 58.2% |
| 47 | 2.20532 | platonic-packing | 2.1272084072 | 3.542% | 57.5% |
| 48 | 2.22456 | platonic-packing | 2.1437183464 | 3.634% | 57.4% |
| 49 | 2.24379 | platonic-packing | 2.1593961897 | 3.761% | 57.3% |
| 50 | 2.24877 | platonic-packing | 2.1808844147 | 3.019% | 56.8% |

Some of our earlier values were matched or beaten by Julien Jacquet on Friedman's page on 22 and 23 December 2026 (n = 14, 18, 19, 20, 22, 24, 26, 28, 29, 30) and are no longer listed.
我们较早的一部分数值已被 Julien Jacquet 追平或超过（n = 14、18、19、20、22、24、26、28、29、30），不再列出。

"Previous best" is the smaller of [Erich Friedman's Packing Center](https://erich-friedman.github.io/packing/tetincub/) and [platonic-packing](https://github.com/alejandrozu/platonic-packing), truncated to 5 decimals.
“原公开最好”取上面两个来源中较小的一个，截断到 5 位小数。

## What is and is not claimed 结论的范围

- Each s is a rigorous upper bound: the certificate gives exact rational coordinates, checked with exact arithmetic. 每个 s 都是严格的上界：证书是精确有理坐标，用精确算术检查。
- Nothing here is proved optimal. 没有证明任何一个是最优解。
- An earlier version (24 values of n, submitted on 2026-12-23) was re-checked by the maintainer of platonic-packing with that project's own two checkers and listed as preliminary: [issue #257](https://github.com/alejandrozu/platonic-packing/issues/257). The values improved after that have only been checked with the two verifiers here. 较早的一版（24 个 n，2026-12-23 提交）已由 platonic-packing 维护者用对方自己的两个检查器复核，并初步收录，见 issue #257。之后改进的数值目前只经过本仓库的两个验证器。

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
