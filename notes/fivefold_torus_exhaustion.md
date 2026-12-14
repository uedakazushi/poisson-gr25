# 五様体の二次元トーラス固定部分を尽くす二十七成分

2026-12-14 / v0.66

[原稿の定理](../papers/sections/fivefold-torus-exhaustion.tex) で、**G 安定化群が二次元トーラスを含む点全体の閉包**は、全 Poisson スキームの相異なる27既約成分の和であることを示した。G 内で双ベクトルそのものを固定するトーラスを扱う。
このうち [Z₀,Z₁](intrinsic_fivefold.md) では一般のトーラス階数は3である。
残る25成分では一般の G 安定化群の単位成分が二次元トーラスとなる。
未知の全成分の一般点での G 安定化群のトーラス階数は高々1である。

## 被約固定成分と大域成分

最大トーラスの被覆 diag(a,b,ρ,a⁻¹,b⁻¹) で、指標 aⁱbʲρᵏ の核の単位成分を ijk と書く。
次表の右列は、各固定部の H 飽和の被約閉包から共通の Z₀,Z₁ を除いたもの。左の個数は固定部分の被約成分数である。

| 方向 | 固定部分の次元と個数 | Z₀,Z₁ 以外に現れる全成分 |
|---|---|---|
| 001 | 4×8、3×12 | [Sp 型二つ](fivefold_zero_global.md) と [第三](fivefold_rank_two_tori.md) |
| 100 | 6×4 | なし |
| 101 | 5×8、4×9 | [S 型六つ](fivefold_s_fixed_decomposition.md) |
| 110 | 6×6、5×2 | [E 型第二16次元成分](fivefold_e_zero_components.md)、[短根第一](fivefold_ab_component.md) と [短根第二](fivefold_rank_two_tori.md) |
| 112 | 4×8、3×4 | [T 型三つ](fivefold_rho_zero_torus.md) |
| 211 | 4×8、3×8 | [非対称型八つ](fivefold_skew_torus.md) |
| 301 | 4×8、3×2 | [ker(a³ρ) の15次元成分](fivefold_rank_two_tori.md) |
| 310 | 4×8、2×2 | [q* を含まない14次元成分](fivefold_a3b_component.md) |

## 短根と E 型第二の別表示

短根の中央化群の導来群は四次二元形式の因子に作用する。四次形式が零の三成分は Z₀,Z₁ へ入る。
非零なら最高係数を1、次の座標を0に正規化できる。この切片の相異なる五成分のうち、
四次形式が (u+m)(u−n)(u²−p) となる四変数多項式族 U(m,n,p,q) は E 型第二16次元成分を支配する。
この同定には、既存表示 Σ(t,z) の二つの Lie 核を同時対角化して一般安定化群の単位成分を ker(ab) と認識する。
固定部分の新しい表示を大域成分として追加しない。

## 検証

```sh
python scripts/verify_fivefold_torus_exhaustion.py
```

[検証器](../scripts/verify_fivefold_torus_exhaustion.py) は PATH 上の Singular を使う。必要なら `--singular /path/to/Singular` で指定する。
各多項式像の閉包の素イデアルをグラフ消去で構成し、交叉の生成元の冪所属、逆包含、相異なる素イデアル相互の非包含を有理数上で調べる。
[証明書](../certificates/fivefold_torus_exhaustion.json) は生成と通常照合の双方を実行した。101,211 の被約分解は表中の既存の証明を用いる。
分類は全トーラス階数二以上の点の閉包に関するものであり、個々の特殊点の軌道表示や全 Poisson スキームの厚みの決定は含まない。
