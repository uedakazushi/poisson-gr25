# 五様体の Ga⁴ 固定スキーム

2026-12-06 / v0.15。主証明は `papers/sections/fivefold-radical-fixed.tex`。

## 結論と分類上の位置

滑らかな五様体 `Y=Z(p03+p14)⊂Gr(2,5)` の単冪根基 U=Ga⁴ による**固定 Poisson スキーム全体**を決定した。
全 126 方向の Poisson スキームの尽くしとは区別する。新しい全既約成分はこの計算からは認証していない。

固定空間は `A⁵ ⊕ Sym³(C⁴)*`、中心重みはそれぞれ 10、5。A⁵ は残り全てと可換する自由因子である。
固定スキームは `A⁵ × Spec(R/I)`。20 変数の I は 35 個の独立二次式で生成される。

- 被約台は、ある Lagrangian 2 平面の 2 変数だけに依存する三次式の 7 次元既約錐 C。固定全体の被約台は正確 1 成分、次元 12。
- C の ideal J は正確 45 個の独立二次式で生成され、素かつ正規。射影次数 90。
- `J²⊂I⊂J`。全 nilradical `N=J/I` は平方零。
- N は純三乗の cubic Veronese 錐上に正確に支持され、その標準次数付き canonical module である。
- 純三乗の非零点における固定全完成局所環は、rational normal scroll S(2,3) の錐に平方零の socle 1 個を加えた 7 変数模型と、9 個の滑らかな変数の積。

この記述は被約点集合だけでなく全 ideal と nilradical の加群構造を含む。包括的な先行性照合と形式証明器による検証は未完了。

## 20 変数模型の自己完結した定義

`f(z)=Σ c_α z^α`、`|α|=3`。変数順は `(z0,z1,z2,z3)`、単項式順は 3 個の添字の昇順組の辞書順。
シンプレクティック行列 J は `J02=J13=1, J20=J31=-1`、他は 0。

三階微分 `D_ijk=∂i∂j∂k f` と

```
T_ij,kl = Σ_ab J_ab D_aij D_bkl
C_jl    = Σ_ik J_ik T_ij,kl
```

を用いる。Poisson ideal I は全添字について

```
6 T_ij,kl - J_ik C_jl - J_il C_jk - J_jk C_il - J_jl C_ik
```

で生成され、その線形包が 35 次元である。根基の ideal J0 は全 T_ij,kl で生成される。これは Hessian `H_f` に対する `H_f J H_f` の全係数とも一致する。

`μ(f;z)=tr(J H_f J H_f)=Σ μ_β(c)z^β` の 10 係数は `J0/I` の次数 2 の基底で、`J0=I+(μ_β)`。
行列 J と ideal J0 を混同しない。

Euler 同型は `ι(z0³)=E122` で正規化した Sp4 同変同型である。自由 5 方向は `[E26,E29,E32,E48,E103]`。検証器は Ga⁴ の共通核から再構成し、全 10 個の symplectic Lie 生成元で同変性を確認する。全 monomial→Euler 座標を証明書に保存した。

## 素性の証明が有限次数検査だけにならない理由

縮約写像 `κ_f:Sym²(C⁴)→(C⁴)*` の像が等方である条件が `T=0`。
その像は最小変数空間なので、零点集合は Lagrangian 平面上の binary cubics 全体である。
LG(2,4) の tautological bundle S に対する `Tot(Sym³ S)` が proper な incidence 解消を与える。

全次数 k で `Sym^k(Sym³ C⁴)→H⁰(LG,Sym^k(Sym³ S*))` が全射。Schur functor の自然分解で残る二行分割 λ ごとに、Borel–Weil の最高 weight 商への全射を取る。重複度空間はそのまま保存される。
高次コホモロジーは全 k≥0 で消滅する。

`P(Sym³ S)` は滑らかな 6 次元なので、Riemann–Roch により h(k) は**全 k≥0**で次数≤6の多項式。
binary cubic の plethysm と Sp4 Weyl 次元公式で k=0,…,6 を計算すると

```
1,20,165,800,2800,7896,19110
```

となる。J0 の正確 Gröbner Hilbert 級数

```
(1+13t+46t²+30t³)/(1-t)^7
```

の係数も全 k≥0 で次数≤6の多項式なので、この 7 値で**全次数**の一致が従う。
ideal の包含と全次数の Hilbert 一致が J0 の素性を証明する。切断環は滑らかな全空間の大域正則関数環なので正規である。

## 全 nilradical と標準次数

`B=⊕_{k≥0} C[u0,u1,u2,u3]_{3k}`、生成元の次数を 1 とする。

```
N_k = C[u0,u1,u2,u3]_{3k-4},  k≥2.
```

したがって N の最小次数は 2、生成元数は 10。
これは `ω_B` の次数規約であり、単に「Veronese module」と呼んで次数を省略しない。

```
H_(R/I) = (1+13t+56t²+16t³-17t⁴+35t⁵-13t⁶-t⁷)/(1-t)^7
H_N     = t²(10+16t+t²)/(1-t)^4.
```

純三乗の写像は `c_α=binom(3,α)u^α`。その 126 本の二次関係が N を annihilate すること、全 μ_β μ_γ が I に入ることを exact Gröbner 除算で検証した。
また 20×10=200 個の積 `c_α μ_β` を同じ 5 次単項式ごとに比較する 144 本の線形 module 関係も全て I に入る。

これらが全次数を生成する理由：総指数 η のもとで、2 次生成元 β と δ を比較すると `|max(β,δ)|≤4`。総次数≥5なら、その上に次数 5 の共通指数 ξ≤η を取れる。次数 3 の関係に `u^(η-ξ)∈B` を掛ければ任意の二つの分割を結べる。
よって明示 module から N への全射があり、上の正確 Hilbert 一致で同型となる。

N は B 上 torsion-free rank 1 なので annihilator は正確に Veronese ideal K。随伴素 ideal は J0 と K の 2 つ。固定全体の非被約支持は `A⁵×Cone ν3(P³)`、次元 9。

参考一次資料：Ornella Greco and Ivan Martino, *Syzygies of the Veronese Modules*, Communications in Algebra 44(9) (2016), 3890–3906, DOI [10.1080/00927872.2015.1027389](https://doi.org/10.1080/00927872.2015.1027389), [arXiv:1403.4796v2](https://arxiv.org/pdf/1403.4796), Theorem 1.11、p.6。2026-12-06 に本文を確認。原典の grading convention と本稿の標準次数を区別し、上の式を基準とする。本研究固有の Poisson ideal と nilradical の同定を、この文献の既存定理として扱わない。

## 純三乗点の固定全形式模型

```
tau = u0*u2-u1²
M = [[u0,u1,v0,v1,v2],
     [u1,u2,v1,v2,v3]]
```

Q は M の最初の 2 列による tau を除く 9 個の 2×2 minor と `u0*tau,u1*tau,u2*tau` で生成される。
固定 25 方向の全完成局所環は

```
C[[s1,…,s9,u0,u1,u2,v0,v1,v2,v3]] / Q.
```

これは `f=z0³` の Sp4 軌道 4 方向を分離し、切片 `c0=1,c1=c2=c3=0` の 9 変数を完全消去して得る。元 ideal と消去後 ideal の双方向包含を Gröbner 除算で確認しており、jet に限定した結果ではない。

`(c4,c6,c9,c10,c12,c15,c19)=(u0,2u1,u2,v0,3v1,3v2,v3)`、`c7=2*tau/3`、他の 8 消去変数は 0。
被約模型は scroll S(2,3) の錐で、nilradical は τ の 1 次元 socle。7 横断変数全てが τ を消す。9 個の滑らかな変数のうち 5 個は自由因子、4 個は純三乗軌道である。
**全 126 方向の完成局所環とは主張しない。**

## 全分類へ戻す具体点

`a=E26+2E29+3E32+4E48+5E103` と置く。

| 点 | 全126接 | G_Y軌道 | Poisson一般階数 |
|---|---:|---:|---:|
| a+ι(z0³+z1³) | 35 | 11 | 4 |
| a+E122 | 48 | 9 | 2 |

第 2 点は全 4×4 Pfaffian が恒等的に零。Euler 4 tensor の最小支持次元は 6 であり、可分解 4 tensor の支持次元 4 と異なるので Gaussian 成分の外にある。
ただし既知の 16 次元の階数 4 成分の境界への非所属までは示していない。
第 1 点では固定族は 12 次元で全接は 35 次元。全接との差 23 方向を落とさずに局所枝を調べることが次の課題である。標本の全接次元だけから新しい全成分を数えない。

## 再現

依存：Python 3、SymPy、python-flint、Singular、およびリポジトリの既存多重ベクトル実装。

```
python3 scripts/verify_fivefold_radical_fixed.py
```

Singular が PATH にない環境では `--singular /absolute/path/to/Singular` を指定する。
この作業環境では `/workspace/scratch/25d421e71b6e/singular-runtime/Singular` を使用した。
証明書は `certificates/fivefold_radical_fixed.json`。通常実行は全係数を再構成して証明書と完全一致を確認する。
`--write-certificate` は証明書を更新する場合だけ使う。全体の素性・全次数の主張には、上の幾何学的証明を併用する。
