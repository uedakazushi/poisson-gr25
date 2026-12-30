# 第六行の四関数が与える既知の非閉軌道

2026-12-30 / v0.113

[第六行を安定な未決集合から除く議論](sixfold_split_four_exclusion.md) に、四関数の全標準形は必要ない。一方、[標準形の検討稿](sixfold_split_four_normal.tex) に現れる具体的な四関数から得た退化因子は、既知の $x_{L_5}$ の退化因子と同型である。以下では四関数と底の括弧を指定し、標準形の尽性を仮定せずにこの一致を検証する。

## 方向の二錐から退化因子へ

基底を $(u_0,u_1,x,y,z)$ の順に取り、$u_1=1,\ u_0=r$ の上で
$$
 w=x/r,\qquad v=y,\qquad B=wv-1,\qquad
 S=(z+rw^2+v^2)/B^2
$$
とする。底の Poisson 括弧 $\eta$ は $\{r,S\}=rS,\ \{w,v\}=-B/2$ で、二組の間は零とする。四関数を
$$
 (s_0,s_1,s_2,s_3)=
 (S,\ -r+S(rw^2+2v/r),\ -1/r+S(v^2/r^2+2w),\ S/r)
$$
とする。$V_*$ を各 $s_i$ の Hamilton 場を列とする行列とし、方向ベクトルのこの枠での座標を $\xi_i$ と書く。

[グラフ座標](../scripts/polyvectors.py) の順を $(h,k,l,m,p,q)$ とする。すなわち直線は
$$
      x=hr+k,\qquad y=lr+m,\qquad z=pr+q
$$
である。方向 $(1,h,l,p)$ と $e=rz+x^2+ry^2,\ Q=xy-r$ に対して、両錐の式を計算すると
$$
 A_*=\frac{e^3}{Q^2}(\xi_0\xi_2-\xi_1^2)=a+rb,\qquad
 B_*=\frac{e^3}{Q^2}(\xi_1\xi_3-\xi_2^2)=b+rc
$$
となる。ただし
$$
\begin{aligned}
 a&=hkm^2+hkq-k^3-k^2lm-k^2p-l^2-lm^2-lq,\\
 b&=-hk^2+hklm-k^2l^2+kl-l^2m,\\
 c&=-h^2k+h^2lm-hkl^2-k^2-kp-l^3-l^2q+lmp .
\end{aligned}
$$
Hamilton 場を $\{s_i,-\}$ で取ると、座標 $(r,x,y,z)$ では $\det V_*=e^5/Q^5$ であり、
$$
 B_*\partial_r A_*-A_*\partial_r B_*
 =-\xi_1 A_*^2+\left(\sum_i s_i\xi_i\right)A_*B_*-\xi_2 B_*^2 .
$$
ここで $\partial_r$ は直線を固定して点を動かす微分である。両式 $A_*,B_*$ はともに Plücker 座標に関して二次、直線上の点に関して一次の式に書ける。具体的な表示を検算器の `check_sections` で照合する。従って相対 Wronskian
$$
        f=B_*\partial_r A_*-A_*\partial_r B_*=b^2-ac
$$
は Plücker 五次の大域切断である。

$(a,c)$ は $(p,q)$ についてアフィン一次で、その係数行列式は $-b$ である。従って $b\ne0$ の開集合で $D=(f=0)$ は $t=a/b$ として $a=tb,\ c=b/t$ と解け、関数体は $\mathbb C(h,k,l,m,t)$ となる。$b$ は $a,c$ のどちらとも互いに素であり、$b=0$ に隠れた因子はない。また $k$ だけを動かし他を零にした直線で $f=-k^5$ だから、その無限遠点は $D$ に入らない。グラフ座標の補集合は既約な Schubert 因子なので、これで $D$ の既約被約性も従う。

## 双ベクトルと旗上の持上げ

検算器に記した $\mathfrak{sl}_5$ の基底の外積 19 項から得る双ベクトルを $\pi$ とする。グラフ座標の順で
$$
                       [\pi,\pi]=0,\qquad \operatorname{Pf}(\pi)=4f .
$$
Jacobi 線形化の階数は $227$、したがって接次元は $252-227=25$ である。$\operatorname{PGL}_5$ 軌道次元は $24$、倍率を加えると $25$ で、ここは Poisson スキームの滑らかな点である。階数はいずれも整数行列を用いて有理数体上で検算する。

旗の開座標 $(h,k,l,m,p,q,r)$ で $\pi$ を左上の六行六列に持つ交代行列 $\beta$ を取る。$r$ との括弧は次の二つを除き零とする。
$$
 \begin{aligned}
 \{r,p\}_\beta/2&=h^2r+hk+kr+l^2r^2+lmr-l+pr,\\
 \{r,q\}_\beta/2&=hkr+k^2-kr^2+lmr^2+lr+m^2r+qr.
 \end{aligned}
$$
底への射を $s$ とすれば、恒等式
$$
 \beta^\sharp(B_*\,dA_*-A_*\,dB_*)=0,\qquad
 s_*\beta=2\eta
$$
が成立する。この倍率は $\pi$ の規格化による。一般点では $r$ を $A_*/B_*$ に取り替えられるから $\beta$ はそこで $\pi$ と零括弧の直積であり、Jacobi 恒等式を満たす。$r$ との括弧は $r$ の二次以下なので $r=\infty$ でも正則である。残る Schubert 因子の一般点では $f\ne0$ であり、二元一次式の比はファイバーの射影座標となる。よって同じ直積表示で持上げは正則に延びる。これで余次元一での正則性が示され、大域的な正則切断を得る。

$D$ 上では二錐の比が $t=a/b$ に一致する。上記の核の等式と $\partial_r(A_*/B_*)=0$ から $t$ は $D$ 上のカシミール関数である。一般階数は $D$ 上で四なので、その関数体の表示から有理中心は $\mathbb C(t)$ となる。

## 正の変形との比較

[非閉軌道の証明書](../certificates/sixfold_nonclosed_arcs.json) の $L_5$ の行だけを取り、[正の変形](../papers/sections/sixfold-nonclosed-arcs.tex) をパラメータ一で評価する。軸は $20$、$m=d=1$、重み十の補正は零である。

二つの双ベクトルは同じ十一の指標を持つ。証明書の四指標の先頭四成分を並べた行列の行列式の絶対値は五で、他の指標はこれらの整数結合である。四指標における $x_{L_5}$ の係数の $\pi$ に対する比は順に $-1,1,1/2,-1/2$ である。実際に全係数で
$$
            \operatorname{diag}(2,-2,2,2,1)_*\pi=x_{L_5}
$$
が成立する。置換は恒等で、全体倍率は一である。

[既知の分類](../papers/sections/sixfold-nonclosed.tex) から、これは対数的標準で閉でない軌道であり、属する既約成分は $\mathcal C_{25,\mathrm{irr}}$ である。[退化因子による一意性](../papers/sections/sixfold-prime-unique.tex) も使えば、この退化因子を持つ構造は非零倍を除き上のものに限る。

## 検算

リポジトリのルートで次を実行する。SymPy と python-flint を用いる。

```bash
python3 scripts/verify_sixfold_split_four_orbit.py
```

[検算器](../scripts/verify_sixfold_split_four_orbit.py) は点の抽出、有限体による階数推定、同型を与える置換の探索を必要としない。
