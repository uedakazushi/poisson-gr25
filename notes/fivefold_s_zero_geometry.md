# 十八次元成分の有理中心とDarboux表示

2026-12-11 / v0.60

証明の正本は [公表用原稿](../papers/sections/fivefold-s-zero-geometry.tex)、
入力は [六パラメータ族と成分性](fivefold_s_zero_component.md) である。

## 確定した結果

六パラメータ族 `Π(t,a,b,c,d,u)` の `(t+1)(t-cu)≠0` 上で、
**全Poisson関数体は二組の標準Darboux対と一つの中心変数の直積**になる。
全有理中心は `C(h)`、二組の有理Darboux対が存在する。
このパラメータ開の全構造はPoisson双有理同型だが、
`G/H` による大域同型を決定したものではない。

大セルの座標を `(x,y,z,r,s)` とし、`z(rz-sy)≠0` 上で

```text
X=x-y²/z, Y=y/z, R=r-sy/z, W=s/z, Q=1/z,
Δ=t-cu, k=d/(t+1), A=uW+t, B=uW+1, P=uW²+(t+1)W+c,
p_R=PX/(ΔR³)-BY/(ΔR²), p_W=-AX/(ΔR²)+uY/(ΔR),
v_R=R((W-k)A-k), v_W=(W-k)P-aR,
H=v_R p_R+v_W p_W-bB/(ΔR), h=Q-H.
```

括弧は `{R,p_R}={W,p_W}=1` だけが非零となる。
上の開は `R≠0, h+H≠0` を満たす `T*(Gm×A1)×A1_h` と正則Poisson同型である。
そこでの階数は全点で4、葉は `h=λ` のfiberで尽くされる。
各有限fiberは非空・既約・連結で、射影閉包は有理四様体となる。
共通安定化部分群 `U41` は `h→h+v` として作用する。

中心生成元はPlücker二次式の比でも書ける。
`A0=xz-y², B0=xs-yr, C0=rz-sy` とすると

```text
N=Δ C0(r-k y)-a C0(u B0+t A0)
  +k((us+z)B0+(ts+cz)A0)+b C0(us+z),
h=N/(Δ C0²).
```

従って葉を与える有理写像は二次pencilである。
fiber全体の既約性は主張せず、有限葉の閉包は明示開に交わる唯一の成分である。

## 証明と検証

全Euler族から十個の座標括弧を直接計算する。
四変数 `(X,Y,R,W)` のPfaffianは `R⁴Δ`。
明示した二組の運動量の全括弧と逆変換を確認する。
`Q` が定めるPoisson導分は四変数上の有理Hamiltonian `H` から来るため、
`Q-H` が中心となる。標準座標に関する四偏微分から中心全体が `C(h)` と分かる。
実際の開の逆同型とfiberの連結性から葉の尽性も得る。

- [検証器](../scripts/verify_fivefold_s_zero_geometry.py)
- [証明書](../certificates/fivefold_s_zero_geometry.json)

```sh
python scripts/verify_fivefold_s_zero_geometry.py --write
python scripts/verify_fivefold_s_zero_geometry.py
```

Python 3、SymPy、python-flintを用いる。全パラメータの有理式恒等式を確認し、
標本点での数値一致を一般式の代用にしない。
形式証明器・外部査読・包括的新規性確認は未実施である。

## 残る範囲

`Δ=0` の層、射影境界の葉、無限fiber、二次pencilの全基底scheme、
有限部分を含む一般全安定化群と大域同型・有理商体は未決である。
今回の結果は零pencilでの全非被約局所環や低次元枝を決定しない。
