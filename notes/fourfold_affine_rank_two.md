# 四様体の次数一以下の階数二構造：被約尽性

2026-12-07 / v0.18

## 結論と証明の正本

Hankel座標で係数次数が一以下の全大域Poisson bivectorがrank≤2ならば、**Gaussianであるか、非零の共通定数因子を持つ**。従って被約台は `G4∪C11∪D7` に含まれる。D7は既存の二つの8次元rank4成分の共通境界である。

完全な証明、全支持基底、Jacobi五式、全場合分けは、主原稿の定理 `thm:fourfold-affine-rank-two`、ソース [fourfold-affine-rank-two.tex](../papers/sections/fourfold-affine-rank-two.tex) を正本とする。

## 再開時に必要な要点

次数一以下のrank条件を偏極すると、定数・一次の全係数の線形包は分解可能二外積だけからなる。この線形空間は共通定数因子型か、固定三平面 `W` の `Λ²W` に入る。前者は [定数因子分類](fourfold_rank_two_geometry.md) に帰着する。

後者の法線は二進三次形式の三軌道で尽くされる。

| 法線代表 | 全affine支持空間 | 全Jacobi式数 | 被約解 |
| --- | ---: | ---: | --- |
| da | 9次元 | 5 | Gaussian六平面、または一定因子を持つ三層 |
| db | 8次元 | 5 | Gaussian A6、一定因子A3、一定因子A4の和 |
| da+dd | 7次元 | 5 | Gaussian六平面 |

純立方法線の開層では全解が `(s,t,G,H)` で表示され、因子は `∂b+2t∂c+3t²∂d`。残る非Gaussian層も純立方・二重根型の因子を持つ。

**最高二次項が零の層は、被約尽性に関して解決済み。** 非零最高二次項G7・L3・T3の全補正も解決し、[全rank≤2被約尽性](fourfold_rank_two_classification.md) に統合した。この結果は全affineスキームの冪零構造や特殊軌道を決定するものではない。三単根支持空間のidealには `x4²` が現れ、被約化を用いている。

## 再現と検証状態

```bash
python3 scripts/verify_fourfold_affine_rank_two.py
```

全22方向、支持空間の全核、全Jacobi五式との生成空間の一致、Gaussian二共通因子、全パラメータの一定因子を有理数上で再計算する。2026-12-07に実行してPASSを確認。有限体・数値標本・高次jet切断・外部CASには依存しない。形式証明器による検証と包括的先行性確認は未実施。
