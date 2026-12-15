# 六様体の混合括弧と位数五固定ファイバー

2026-12-15 / v0.82

六様体から射影四次元空間への Poisson 射影を扱う。証明とパラメータ表は
[本文](../papers/sections/sixfold-mixed-projection.tex)に収めた。

* Heisenberg 固定因子と反対符号の非自明指標部分の混合括弧は両符号で単射（720 次元）。従って非固定因子を指定すれば固定因子は高々一つである。
* 射影先の固定スキームは次数 16 の被約完全交叉で、五次曲線二本と直線六本の錐となる。非零の射影値を指定し、位数五の対称性を一つ保つ解をスキームとして決定した。六直線外では被約一点または五点で、Bring 三重被覆の分岐値は十二交点である。
* 対応する直線上では最大トーラス固定の十二直線に加え、四つの比で五平面または五直線が現れる。Heisenberg 全体を固定すると二直線になり、二つの比で埋込点が現れる。反転も Poisson となる解も本文の通り決定した。
* 非零射影値が Heisenberg 固定でも、解の Heisenberg 内の安定化群が自明な場合の尽性は未決定である。

検証はリポジトリ直下から `python scripts/verify_sixfold_mixed_projection.py` を実行する。SymPy、python-flint と Singular を用いる。添付の [JSON](../certificates/sixfold_mixed_projection.json) は二通りの圧縮行列式の全係数、最大公約数、特殊化条件などを含む。再生成には `--write` を指定する。
