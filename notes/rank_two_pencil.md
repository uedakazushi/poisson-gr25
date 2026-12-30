# 一次中心に滑らかな四様体を定める鉛筆がある場合

2026-12-30 / v0.109

[一次中心の三次テンソル](../papers/sections/rank-two-central-cut.tex) と [錐上の階数条件](../papers/sections/rank-two-cone.tex) の帰結である。

**命題。** 六様体の一般階数二の正則 Poisson 構造で $\mathfrak t_\pi=0$ とする。一次独立な Poisson 超平面が三つあり、うち二つの共通零点が滑らかな余次元二切断なら、構造は Euler 族に属する。三つの共通零点の滑らかさは不要である。

三つで滑らかな $V_5$ を切り出す場合には [Euler 像の Jacobi イデアル](../papers/sections/linear-section-v5-families.tex) を使うこともできる。ここでは余次元二までの滑らかさで十分な理由を示す。

## 七形式の核

$A=\wedge^2V^\vee$ とする。二つの式の張る鉛筆 $L$ を [標準形](../papers/sections/linear-section-restriction.tex)
$$
       \ell_0=p_{03}+p_{14},\qquad \ell_1=p_{13}+p_{24}
$$
に取り、$B=A/L$ とする。$\delta\in\wedge^5 B$ で $\ell_0\wedge\ell_1\wedge\delta$ が Plücker 錐の全ての接空間で零になるものの空間を $K$ とする。体積を固定して $\wedge^5 B\simeq\wedge^3 B^\vee$ と見る。次を示す。

1. $\dim K=6$ で、射影化した可分解元は五次有理正規曲線である。
2. $K$ の各元は三ベクトルとして高々六次元の部分空間に支持される。

実際、非零の可分解元に対応する三次元空間を $D\subset B^\vee\subset\wedge^2 V$ とする。条件は一般の二平面 $U$ で $D\cap(U\wedge V)\ne0$ である。固定した階数四の $b\in D$ が $U\wedge V$ に入るには $U^\perp$ が $b$ に関して等方的でなければならず、$U$ は $b$ の四次元の像に入る Lagrange 平面となる。従ってその族は三次元である。階数二の $b$ なら対応する平面と交わる条件で次元は四である。$\mathbb P D$ は平面なので、六次元を覆うには全てが可分解でなければならない。

従ってこれらの平面は共通直線を持つか、固定した三次元空間に入る。後者は一般の $U$ に交わらないから
$$
                 D=v\wedge\ker h,\qquad h(v)=0 .
$$
逆にこの形なら $v\wedge(U\cap\ker h)$ を使えばよい。$D\subset L^\perp$ より $\ell_i(v,-)$ はいずれも $h$ の倍数である。標準形の連立一次式から、射影的に
$$
       v=s^2e_0+st e_1+t^2e_2,\qquad h=s e_3^\vee+t e_4^\vee
$$
で尽きる。

$E=\langle e_0,e_1,e_2\rangle$、$F=\langle e_3,e_4\rangle$、
$M=\wedge^2 E$、$N=(E\wedge F)\cap L^\perp$ とする。$D$ の最高外積は $v\wedge E$ の最高外積と $v\wedge(te_3-se_4)$ の積で、$\wedge^2 M\otimes N$ に入る。前者は $\wedge^2 M\simeq E\otimes\det E$ の下で射影的に $v$ である。後者は三次の全単項式を座標に含む。したがって積の座標が五次の全単項式を張り、主張した曲線と $\dim K\ge6$ を得る。

逆の不等式は [整数検算器](../scripts/verify_rank_two_central_cut.py) の関数 pencil で確認できる。大セルの75点で、二つの一次式と商の八座標から選んだ五座標を錐接空間の基底で評価し、七次行列式を作る。56列の行列は有理数上で階数50なので核の次元は高々6である。これで曲線が $K$ を張る。$\dim\wedge^2 M=3$ より $\wedge^2 M\otimes N$ の各元は $M$ と $N$ 内の高々三つのベクトルで書ける。第二の主張も従う。

## 第三の一次式の役割

三つの式は錐の中心に入る。鉛筆の根基が動くから、一次中心の系により双ベクトルを表す五形式は
$$
             \alpha=\ell_0\wedge\ell_1\wedge a\wedge\beta
$$
と書ける。$a\in B$ は第三の式、$\beta\in\wedge^2(B/\mathbb C a)$ である。一般点で錐の接空間に制限し、三つの微分の共通核を取ると、その四次元空間上で $\beta$ の階数は二以下である。これは制限した $\alpha$ の可分解性による。従って
$$
                     a\wedge\beta^2\in K .
$$

- $\beta$ が階数六なら、七次元空間上の二形式の平方は体積による双対化で、一次元の根基と残り六次元の非退化二ベクトルの外積に移る。従って $a\wedge\beta^2$ に対応する三ベクトルの支持は七次元であり、第二の主張に反する。
- 階数四なら $a\wedge\beta^2$ は非零かつ可分解である。上の記述により $\alpha$ に現れる全ての一次式は $D=v\wedge\ker h$ を消す七次元空間の中に取れる。ところが行列 $v\otimes h$ が錐の点 $x\wedge y$ に誘導する接ベクトルは $v\wedge(h(x)y-h(y)x)$ で $D$ に入る。従って $\alpha$ の制限との縮約は零であり、一般点で持上げの像に入る。射影すると葉に接する非零大域場となり仮定に反する。
- 残る階数二では $\alpha$ は可分解である。これが結論である。

## 鉛筆だけの場合の未解決点

第三の式がなければ $\alpha=\ell_0\wedge\ell_1\wedge\gamma$、$\gamma\in\wedge^3B$ までは従う。一般の $U$ で $S_U=(U\wedge V)\cap L^\perp$ と置くと、条件は $\gamma|_{S_U}$ の可分解性である。すなわち $(\iota_\xi\gamma)\wedge\gamma$ の $S_U$ への制限の消滅は $\xi\in S_U$ に対して課される。固定した任意の $\xi\in B^\vee$ について同じ式が $K$ に入るとはまだいえない。ここは全点の尽性に必要な区別である。
