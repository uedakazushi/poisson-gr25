# 第四成分の一般全完成環と横断長5

2026-12-14 / v0.69

[主原稿](../papers/sections/sixfold_diamond_length.tex) で [第四成分](sixfold_q30_diamond.md) C₂₆,◇ の非空開における全完成環を決定した。

    ℂ[[s₁,…,s₂₆,u,v]]/(uv,u³,v³)

横断環の Hilbert 関数は (1,2,2) で長さ5。全環は Cohen–Macaulay、型2、非 Gorenstein で、冪零根基は三乗零である。q30 にこの一般完成環を適用しない。

大セルの一次部分が一定の標準形を取り、アフィン一次以下の81方向に、一次部分と可換な同次二次8方向を加えた。関数体上で三つの二次障害列を加えた階数は62、加える前の標本階数は61である。従って全 Jacobi 余核への二次像は高々一次元となる。全252方向での非退化な二次式と三次生成の小行列式、実在する26変数族と動く二接方向を併用して相対 ideal を得た。

[検証器](../scripts/verify_sixfold_diamond_length.py) と [証明書](../certificates/sixfold_diamond_length.json) はリポジトリ直下から python scripts/verify_sixfold_diamond_length.py で照合する。
