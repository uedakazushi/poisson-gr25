# b*の正則形式枝と十四次元形式枝の尽性

2026-12-10 / v0.58

## 確定した結果

全九法環 `A=C[[x0,...,x8]]/I` の次元は2である。
十三軌道方向を戻した全Poisson環では、次を区別して決定した。

- **正則15次元形式枝は正確に四つ**：既知のSp1・Torus・Ga・S3の指定枝。
- **14次元形式枝は正確に二つ**：既知の二14成分の正則な完成。
- 本ノートの論法が残す候補は特異15次元枝だけであり、[負軸と全六枝](fivefold_s45_boundary.md)の結果がこれも排除する。

証明の正本は [主原稿の節](../papers/sections/fivefold-bstar-branches.tex) の
`thm:fivefold-bstar-exact-four-regular-branches` と
`prop:fivefold-bstar-exact-two-fourteen-branches`。
全六形式枝の尽性と各通過大域成分の全完成の単枝性は、負軸の結果を併用して確定した。
全非被約環の最小関係式と十項の準素分解は [全接錐の計算](fivefold_bstar_cone.md)を加えて決定した。

## 軸を含む形式枝の一意性

`lem:fivefold-bstar-smooth-axis-unique-branch` は次の一般事実である。
有限型被約CスキームXの点bを通る代数的曲線Cがbで滑らかで、
XがCの一般点で正則なら、Cの形式完成を含むXの形式枝は一つだけである。

`B=O_{X,b}`、`J=I_C` とすると、excellent性から
`B_J -> Bhat_(J Bhat)` は正則写像である。
`Bhat/J Bhat=C[[t]]` なので局所化先は局所環であり、正則な始域と正則fiberから正則となる。
従って `J Bhat` に含まれる最小素は一つだけである。

適用する軸は**全Euler空間内の実際の多項式曲線**であり、
九法形式切片の代数化は仮定しない。被約Poisson環の正則性を用いる。
全Poisson環そのものはLやP1の非零点でも非被約である。

| 正軸 | 非零点の全環 | 唯一の通過形式枝 |
|---|---|---|
| L | `C[[14,t,a,b]]/(a²,ab,b²,at,bt)` | Sp1 |
| Q | `C[[15]]` | Torus |
| P1 | `C[[14,u,v]]/(uv,v²)` | S3 |

P0とP_halfの非零点の全環は `C[[14,y]]/(y²)` なので、15次元形式枝には含まれない。
全局所環の入力は [境界群と二曲面](fivefold_qstar_boundary_groups.md)、
[P1全局所環](fivefold_p1_complete_local.md)、[14二成分](fivefold_qstar_open_local_structure.md)。

## 正則枝の尽性の仕組み

八次必要台による五平面と、[第五平面の正則枝排除](fivefold_bstar_residual_branch.md)を用いる。
正則二次元枝の接平面は残る四平面のいずれかであり、R同変な正則パラメータを取れる。

| 枝 | 二パラメータの重み | 一意性の根拠 |
|---|---|---|
| Sp1 | 4,0 | 零重みパラメータを0にすると全L軸 |
| Torus | 2,0 | 同様に全Q軸 |
| Ga | −1,0 | 全正座標が0、非正全環の `c g²=0` と整性からg=0 |
| S3 | 1,−1 | 負パラメータを0にすると正軸。P0/P_halfを除きP1に限る |

これで、同一接平面に高次で接する**別の正則枝**も排除される。
同じ接錐成分を持つ特異枝の排除には、上記の負軸の結果を追加する。

一次元横断枝については、正規化の固有一様化元の重みが正・負・零かで
全正・全負・全零切片へ入る。全正五曲線、全負一曲線、全零二直線のうち、
P0/P_half以外は既知二次元横断枝に含まれ、最小素ではない。
従って14次元枝は正確二つとなる。

## 一次資料

- [Stacks, Tag 07QS](https://stacks.math.columbia.edu/tag/07QS)：有限型体上の環のexcellent性とG-ring性。
- [Stacks, Tag 07C0](https://stacks.math.columbia.edu/tag/07C0)：正則環準同型の局所化。
- [Stacks, Tag 031E](https://stacks.math.columbia.edu/tag/031E)：平坦局所写像の始域とfiberが正則なら終域も正則。
- [Stacks, Tag 0C27](https://stacks.math.columbia.edu/tag/0C27)：excellent局所環の形式枝と正規化。

2026-12-10に上記一次資料の該当記述を確認した。
本節での軸一意性補題はこれらの標準事実からの短い帰結であり、それ自体の新規性を主張しない。

## 再現と残る核心

```sh
python scripts/verify_fivefold_bstar_branches.py --write
python scripts/verify_fivefold_bstar_branches.py
```

[検証器](../scripts/verify_fivefold_bstar_branches.py)は全正像消去と全Jacobi再代入、五曲線、
全Euler多項式軸、全126接・軌道階数、五接平面の重み、零軸の包含を再計算する。
[証明書](../certificates/fivefold_bstar_branches.json)は既存の全環入力を明示する。
Ga枝とSp1・Torus・14二枝の四つの交叉idealの和も独立に再計算する。
主張の全次数の尽性には原稿のexcellent完備化・同変グラフの証明を併用する。
有限jet安定性、形式証明器、外部査読による認証ではない。

特異な追加枝は排除済みである。次は全九法環のnil・埋込構造を調べる。
被約六枝とそれらの全交叉が決定したことを、全非被約環の準素分解と混同しない。
