# 十八次元成分の有理中心とDarboux表示

2026-12-12 / v0.62

証明の正本は [公表用原稿](../papers/sections/fivefold-s-zero-geometry.tex)、
入力は [六パラメータ族と成分性](fivefold_s_zero_component.md) である。

## 確定した結果

六パラメータ族 `Π(t,a,b,c,d,u)` の `(t+1)(t-cu)≠0` 上で、
**全Poisson関数体は二組の標準Darboux対と一つの中心変数の直積**になる。
全有理中心は `C(h)`、二組の有理Darboux対が存在する。
このパラメータ開の全構造はPoisson双有理同型である。
[大域同型と全群](fivefold_s_zero_full.md) は表示族の全パラメータで決定した。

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
有限葉の閉包と固定因子は以下で区別する。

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

## p12 チャートでの全分類と射影境界

[全葉と基底の証明](../papers/sections/fivefold-s-zero-leaves.tex) は表示族全体 t+1≠0 で有効である。

- p12≠0 は A5。(ξ,η,ζ,τ,q)=(X/R,Y−WX/R,1/R,−W/R,Q+WY/R) で最初の四変数は定数括弧、q との括弧は一次となる。Δ≠0 では q を h に置き換える多項式自己同型により定数直積になる。全階数四の開はちょうどこの A5、各有限 h の葉は A4 である。
- Δ=0 では L=η−cξ, M=ζ−uτ と q の多項式補正で、標準一対と三変数括弧に分かれる。後者は (b−kL)∂L+(kM−au)∂M と補正した q 方向の外積。k=b=au=0 なら一般階数二で中心はこの三変数の有理関数体、その他では一般階数四で中心は ℂ(bM+auL−kLM) である。
- 全パラメータで D=V(p12) は整な Poisson 因子。e4 を含む二平面の P² はその中の Poisson 部分で、定数括弧の A² と零点の無限遠直線に分かれる。A² 上の係数は −u。残りは (P²−点)×P¹ 上の A¹ 束で、全二次元葉は本文の三角線形常微分方程式の非定常極大積分曲線の逆像、零点の上は各点が零次元葉となる。積分曲線には解析接続を含める。
- Δ≠0 かつ k≠0 なら有限二次 member は整、無限 member は 2D。基底は完全交叉。本文の二つの線形成分条件の一般長は二、二次式の根による成分の一般長は根の多重度の二倍である。k=0 では固定因子 D を一度除き、線形 pencil の被約基底を得る。

[同型・葉の共通検証器](../scripts/verify_fivefold_s_zero_moduli.py) の [証明書](../certificates/fivefold_s_zero_moduli.json) を生成・通常照合済み。表示族の飽和の外にある成分境界の全軌道や葉の分類は未決である。
