# F零定数正共鳴の全五枝環

2026-12-08 / v0.45

## 確定した全環と大域帰属

対象は全126方向のPoissonスキームの点
\(q_0=\Pi_F(0,-3/2)\) である。主原稿の
`sec:fivefold-f-positive-zero`、主定理
`thm:fivefold-F-positive-zero-entire` に全証明を置く。

\[
\widehat{\mathcal O}_{\mathcal P_5,q_0}
=\mathbb C[[s_1,\ldots,s_{13},a,b,c,d,e]]/J,
\quad
J=(ac-bd,ad,ae,bd-bce,d^2+de).
\]

全環は15次元、埋込み次元18、Hilbert–Samuel重複度6の
Cohen–MacaulayかつGorenstein環であり、完全交叉ではない。
十三平滑因子を除く最小自由分解のBetti数は `(1,5,5,1)`。
埋込随伴素はなく、五つの被約形式枝はいずれも正則15次元である。

| primary ideal | 一般長 | 大域成分 | 実族 |
| --- | ---: | --- | --- |
| `(c,d,e)` | 1 | `C^F_15` | `Sigma_F(v,u)=Pi_F(u,-3/2+v)` |
| `(a,c,d)` | 1 | `C^{*,6}_15` | `Sigma_T(u,z)` |
| `(a,b,d)` | 1 | `C^{L'}_15` | `Sigma_A(t,eta)` |
| `(a,b,d+e)` | 1 | `C^{1,L}_15` | `Sigma_D(t,eta)` |
| `(a-be,d-ce,e^2)` | 2 | `C^{F,+}_15` | `Sigma_+(u,t)` と実ribbon |

これら五primaryの交叉が正確に `J` である。
五大域成分は既知で相異なり、同点を通る大域成分もこの五つで尽くされる。
本局所環の五枝は既知成分に帰属し、新しい大域成分として重ねて加算しない。

nilradicalは `(bd)`、平方零で、annihilatorは `(a,d,e)`。
従って `C[[b,c]]` 上自由階数1で、F+被約枝全体に支持される。

## 全次数の証明に必要な入力

有限jetの安定性は用いない。証明の有限入力は次の通りである。

1. `verify_fivefold_f_zero_resonance.setup(-3/2,...)` の全Jacobi階数108、
   H軌道13、法5と全二次余核。
2. 既知の `q_+(t)`, `N_+(t)`, `q_T(t)` をアフィン係数次数でスケールした
   二変数実族。`u=0` へ全係数が正則に延長する。
3. 新しい `Q(t,delta,eta)` の42個の正次数Euler係数から得る二実曲面。
   全Jacobiを満たし、原点で五族の軌道込み法階数は各15となる。
4. 五曲面の全係数を同時に含む一つの線形切片。十三軌道方向、五法方向、
   108像方向が全126方向の直和を与える。五曲面の軌道座標は
   **全パラメータで**零であり、法座標は本文の表の有理式に正確に一致する。
5. `Sigma_+(u,t)+epsilon*K(u,t)` の全Jacobi恒等式。
   十三Lie作用で軌道成分を消す行列は原点で単位行列となり、
   同じ切片に閉ribbonを得る。全ての分母は原点で単元である。

十三軌道因子の形式分離と108像変数の陰関数消去の後、
四つの平面とribbonへの消滅から全残余ideal `I` は `J` に含まれる。
`J` の五生成元の二次初期形式は独立で、全二次余核と同じ五次元空間を張る。
従って `J=I+mJ` となり、Nakayamaにより **全 `I=J`** を得る。

### 最終法座標の正規化

共通線形切片の法座標を `(a0,b0,c0,d0,e0)` とする。
F+曲面は `(0,u,-t/(t-1),0,0)`、補正後ribbonのidealは

\[
(a_0-b_0 A(c_0)e_0,\ d_0-D(c_0)e_0,\ e_0^2),
\]

\[
A(r)=-\frac{(r-1)(r+1)}{2r^3-r^2-4r-2},\qquad
D(r)=-\frac{3r(3r^2+3r+1)}{2(2r^3-r^2-4r-2)}.
\]

`A(0)=-1/2`, `D'(0)=3/4` であり、

\[
a=a_0/A(c_0),\quad b=b_0,\quad
c=2D(c_0)/3,\quad d=2d_0/3,\quad e=e_0
\]

が四つの被約平面を保ったままribbonを標準形へ移す。
`c0=-t/(t-1)` の逆は **`t=c0/(c0+1)`** である。
最初の法基底 `N0,...,N4` に対する一次部分は
`(x0,x1,x2,x3,x4)=(-a/2,b,-c,3d/2,e)`。

## 追加二曲面の同定

`Sigma_A(1/2,1)` と `Sigma_D(1/2,1)` はともに全接15、G/H軌道14/15。
本文に記した交代形式保存行列によって、全126Euler係数でそれぞれ
`Lprime` 標準代表の `-sqrt(2)/4` 倍、`L` 標準代表の `-3i` 倍へ移る。
根基倍率・行列式と全係数等式を `Q(i,2^(1/4))` 上で厳密照合する。
安定化Lie型だけを同定根拠にはしていない。

## Pfaffian、交叉、検算に役立つ代数

本文の5×5交代行列の符号付き主Pfaffianは `(1+c)` 倍の五生成元。
全25個の四次小行列式まで厳密照合し、
Buchsbaum–Eisenbudの完全性判定で最小完全解像とGorenstein性を得る。
引用は `BuchsbaumEisenbud1973`, §1 Theorem/Corollary 1, pp.260–261。

被約枝の二枝交叉は、`F/Lprime`, `F/L`, `Tstar6/L` の三組が13次元、
他の七組が14次元で、全て正則被約である。
被約三枝交叉のうち `F/Tstar6/Fplus` と `Lprime/L/Fplus` は14次元、
他は13次元。四枝以上の共通交叉は13次元である。

primary F+部分との交叉は区別する。
`Tstar6/Fplus` と `Lprime/Fplus` は十三平滑因子を除いて
`C[[b,e]]/(be,e^2)` と `C[[c,e]]/(ce,e^2)` となる。
その二交叉には原点に支持される平方零部分がある。
`Tstar6/Lprime/primary Fplus` の三重交叉は
`C[[e]]/(e^2)` と十三平滑因子の積。
これらの交叉の埋込構造は全環自体の埋込素ではない。

パラメータ `b+c`, `a+c+e` によるArtin商は
基底 `1,c,d,e,e^2,e^3` を持ち、socleは `C e^3`。
長さ6・type 1の独立な確認になる。

### 二次・四次初期障害との関係

全idealは五元で生成されるが、局所標準基底には `b*c*e^2` が現れる。

\[
bce^2=e(bce-bd)+\{c(ae)-e(ac-bd)\}.
\]

従って四次初期式は、全五生成元のS多項式から生じる。
二次初期idealや四次までの初期idealを全idealに置き換えてはいけない。
特に `bd-bce` の三次項は実ribbonの埋込みを記録している。

`b` を可逆にすると `d=ce` であり、残るidealは
`(c(a-be),ae)` に簡約される。
`a/b=U`, `e=-V`, `c=W` とすれば
`(UV,W(U+V))` となり、非零定数正共鳴の既知三枝CI型と整合する。
この記述は形式環の当該局所化の計算であり、形式座標を大域的な座標と仮定しない。

## 再現資産と確認範囲

- 原稿：`papers/sections/fivefold-f-positive-zero.tex`
- 検証器：`scripts/verify_fivefold_f_positive_zero.py`
- 証明書：`certificates/fivefold_f_positive_zero.json`
- 依存する入力スクリプト・L標準代表証明書のSHA256は新証明書内に記録する。

```bash
python scripts/verify_fivefold_f_positive_zero.py --write
python scripts/verify_fivefold_f_positive_zero.py
```

依存ライブラリは既存と同じ SymPy と python-flint。
保存済み正式ソースから再計算でき、`build/` の探索用pickleやSingularは不要である。
証明書の生成、通常照合、数学的独立監査、組版の実行状態は
全体の `REPRODUCIBILITY.md` を正本とする。
形式証明器・外部査読・具体的五枝型の包括的先行性確認とは区別する。

## 残る範囲

この点の全環・全形式枝・厚み・大域帰属は解決済みである。
五様体の全大域成分の尽性、Eの残る共鳴層、T*表示族の純指標・零指標境界、
他のE/F境界点と全正fiberの未分解部分は本結果の射程外であり、研究方針の優先順位に従う。元E/F交点自体は [全環ノート](fivefold_ef_full_local.md) で解決済みである。
