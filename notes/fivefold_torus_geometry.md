# 二トーラス三成分の関数体と算術的な葉の変化

2026-12-07 / v0.30。
証明の正本は `papers/sections/fivefold-torus-geometry.tex`、
`thm:fivefold-torus-logarithmic` と `thm:fivefold-torus-arithmetic-leaves`。
全局所環・大域成分の同定は [二トーラス成分](fivefold_rho_zero_torus.md) を使う。

## 結論と適用範囲

既知の実直線 `ell_0(t),ell_2(t),ell_1(t)` は、それぞれ
`C^(0,T)_(15,1), C^(0,T)_(15,2), C^(0,T)_(15,n)` にH稠密である。
三直線すべてについて、有限パラメータ `t != 0` の全関数体を
階数四のlog-canonical五次元トーラスとして記述した。

- `t` が有理数でなければ、全有理Poisson中心は `C`。
  表示した稠密トーラスを通る全ての葉は、五様体全体にZariski稠密である。
- `t` が非零有理数なら、全有理中心は `C(h_t)`。
  `h_t` は下表の指数方向を原始整数ベクトルへ直したLaurent単項式である。
  トーラス内の各葉は `h_t=constant` の一ファイバーで、`Gm^4` と同型。
  これらの大域葉の閉包は有理四様体である。
- 共通点 `t=0` では中心は `C((ac-b²)/b²)`。
  `ab != 0` 内の各ファイバーは一枚の葉で `Gm² x A²` と同型。

従って新三成分には、代数的に可積分な構造の可算族と、
Zariski稠密な一般葉を持つ構造の両方が稠密に現れる。
「中心C・葉稠密」は **very general** な構造について成立する。
非空Zariski開上の全点について成り立つという意味の「一般」には置き換えない。
射影境界上の全ての葉と、表示した稠密族の外の特殊構造は未分類。

## 明示的なCasimir方向

標準チャートを `(a,b,c,d,e)` とし、`F=ac-b²` とおく。

| 軸 | 関数 | Casimirの指数方向 |
|---|---|---|
| 0 | `(b,F,D)`, `D=tde-8` | `(16-3t,t-8,t-4)` |
| 1 | `(F,K)`, `K=b(tde-8)-ctd²` | `(t-2,4-t)` |
| 2 | `(b,R)`, `R=ac(tde+8)-bt(ae²+cd²)+b²(tde-8)` | `(8-3t,t-4)` |

非有理数指数の式を有理関数と呼ばない。
全`t`で有理な閉一形式 `sum v_i(t) df_i/f_i` が葉を定めるが、
有理Casimirになるのは指数方向が有理的な場合だけである。
例えば`t=1`では、軸0/1/2の原始Casimirをそれぞれ
`b^13/(F^7 D^3)`, `K^3/F`, `b^5/R^3` と取れる。

## 完全な有理座標

軸0は `(a,b,F,d,D)`、軸1は `(c,d,D,F,K)` を使う。
軸2は

`D=tde+8`, `A=aD-btd²`, `C=cD-bte²`, `H=AC-64b²=DR`

を用いて `(A,b,H,d,D)` とする。
各五座標の非零開は実際に `Gm^5` と同型である。
逆変換、全括弧、定数反対称行列の核は本文と証明書にある。
全四次Pfaffianの最大公約数は定数倍の`t`なので、任意の`t != 0`で階数四。
定数係数行列と`t`の係数行列を縦に重ねた行列の階数は五であり、
非有理`t`で整数核が零となる。

全有理中心の計算にはLaurent単項式の整数核を用いる。
証明は本文中に与え、全関数体を単に一つの既知Casimirで代用しない。
葉はlog座標の定数分布を積分した複素解析的部分群の剰余類である。
整数核が原始階数一ならその部分群は代数的四トーラス、零ならZariski閉包は全五トーラス。

## 既存rho型との双有理な相違

Goodearl--Launois (2011), Proposition 5.2(a), Corollary 5.3 により、
log-canonical Poisson関数体には `{f,g}=1` を満たす有理関数対が存在しない。
従って三族の`t != 0`は、`t`が有理数で葉の閉包が有理な場合も、
既存の線形Poisson因子と定数symplectic因子の積型rho族とは
双有理Poisson同型でない。
共通点`t=0`には `{d,-e/8}=1` があり、この不変量は退化で変化する。

一次資料は K. R. Goodearl and S. Launois,
*The Dixmier--Moeglin equivalence and a Gelfand--Kirillov problem for Poisson polynomial algebras*,
Bull. Soc. Math. France **139** (2011), 1--39,
<https://www.numdam.org/item/BSMF_2011__139_1_1_0.pdf>。
2026-12-07に本文pp.32--34のProposition 5.2(a)とCorollary 5.3を確認した。
一般的なlog-canonical理論は既知の入力であり、ここでの具体的な三族の座標・算術層を
既存文献が既に扱っているかの包括的先行性確認は未了。

## 再現と検証状態

```sh
python scripts/verify_fivefold_torus_geometry.py --write
python scripts/verify_fivefold_torus_geometry.py
```

SymPyと既存の全Euler・Schouten表示を使う。
新証明書の生成と通常照合を実行し、全Jacobi、双方向の有理逆変換、
全十括弧、全四次Pfaffian、整数核の必要十分条件を支える行列階数を確認した。
中心・葉の完全性とvery generalな構造への移行は本文の証明を併用する。
形式証明器・外部査読は未実施。
