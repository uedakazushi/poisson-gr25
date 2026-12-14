# Ω₈ 上で両端に会う族は Z₀, Z₁ の共通因子

2026-12-14 / v0.74

[両端に会う四次元成分](../papers/sections/fivefold-omega8-polar.tex) について、κ を動かした復元像の H 飽和閉包を Dₚₒₗ とする。[命題と証明](../papers/sections/fivefold-omega8-p1.tex) で Dₚₒₗ は Z₀ と Z₁ の両方に含まれる十五次元既約閉部分と分かった。この族から新しい全 Poisson 既約成分は生じない。Z₀ と Z₁ の交叉に他の成分があるか、通常交叉がこの因子に沿って被約かは確定していない。

## 一般安定化群

変数を e = (κ−1)w と替え、Euler 倍率 t で分母を払う。標本 (κ, B, t, w) = (2, 3, 1, 2) では G 軌道微分、H 軌道微分、H と四つの自由変数を合わせた微分の階数が順に 12, 13, 15 となる。最後の階数から Dₚₒₗ は十五次元以上である。

G 軌道微分の三つの多項式関係は標本で独立な十二行から求め、全行で記号的に検査した。これらの五次行列は互いに可換で、一つは根基 shear の非零方向である。残る二つに対するトレース対の行列式は標本で 609280。従って一般安定化群の単位成分は二次元トーラスと一次元加法群の直積になる。

## 同時固定部分と帰属

トーラスがこの shear と可換であることから、一般点は [S 固定部分](../papers/sections/fivefold-s-fixed-decomposition.tex) の中でさらに U₂₄ に固定される点に共役である。全 Jacobi 式と二つの垂直 Pfaffian を課すと、同時固定部分で四次元以上のものは一つの線形空間 Λ に限られる。極大トーラス、shear と倍率は合わせて五次元なので、H 飽和で増える次元は高々十一である。従って Dₚₒₗ は Λ の H 飽和閉包と一致する。

| Λ を含む S 固定素の番号 | その H 飽和閉包 |
| --- | --- |
| 6, 9 | Z₀ |
| 7, 8 | Z₁ |

[共通模型](../scripts/verify_fivefold_omega8_model.py) と [S 固定素の生成元](../scripts/verify_fivefold_s_fixed_decomposition.py) を入力とする。[検証器](../scripts/verify_fivefold_omega8_p1.py) は全式の代入、三つの関係、可換性、小行列式、同時固定部分のイデアル所属、Λ の四つの包含を再計算し、[証明書](../certificates/fivefold_omega8_p1.json) と照合する。

    python scripts/verify_fivefold_omega8_p1.py
