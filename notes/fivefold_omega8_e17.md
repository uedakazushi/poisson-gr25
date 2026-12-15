# 五様体の Ω₈ 上の二曲面 E₁、E₇ と十五次元成分

2026-12-15 / v0.75

[Ω₈ 上の曲面表](../papers/sections/fivefold-omega8-surfaces.tex) の E₁、E₇ について、[一般ファイバーから降下した十四次元閉集合](../papers/sections/fivefold-omega8-descent.tex) を含む全 Poisson 既約成分は、各々ちょうど一つある。

| 閉集合 | それを含む唯一の全成分 | 同定に使う既知の直線 |
|---|---|---|
| C(E₁) | $C^{0,\mathrm{Sp}}_{15,2}$ | [零共鳴の第三直線](../papers/sections/fivefold-zero-global.tex) の $R_2(\sqrt 3-2)$ |
| C(E₇) | $C^{0,T}_{15,\mathrm n}$ | [四つの局所枝の第二直線](../papers/sections/fivefold-rho-zero-torus.tex) の $\ell_1(5/2)$ |

## 標本から既知成分へ

[命題と証明](../papers/sections/fivefold-omega8-e17.tex) では $\kappa=2,\ q=1$ とし、E₁ では $r=3,\ s=2$、E₇ では $H=t=2$ を取る。どちらの標本 $\pi$ でも $H$ 軌道の次元は十三、全 Jacobi 微分の階数は百十一である。全接次元十五に達するには、軌道に横断する二方向の同時積分が必要になる。これを次の多項式族で実現する。

$$
\Phi(\alpha,\beta)=\pi+\alpha V+2(\alpha-\gamma)\beta X
                    +2\beta^2(Y_0+\alpha Y_1).
$$

$\gamma$ は順に $1/3,\ 5/18$ とする。無限小安定化作用の固有空間で $V,X$ を取り、重み二の空間で $Y_0,Y_1$ を解く。$T=[X,X]$ は非零だが、$[\pi+\alpha V,Y_0+\alpha Y_1]=-(\alpha-\gamma)^2T$ により自己括弧の全係数が消える。検証器は全対の括弧と、二偏微分を作用列に加えた階数十五を検査する。これで $\pi$ は全スキームの十五次元正則点であり、$\Phi$ の像の $H$ 飽和閉包はそこを通る唯一の成分である。

同じ成分上で、E₁ では $\Phi(0,52/3)$、E₇ では $\Phi(0,1638/5)$ も全 Jacobi 微分の階数が百十一となる。これらの正則点を交代形式を保つ行列、最大トーラス、外部倍率により表の点へ移す。計算は $\mathbf Q[\sqrt3]$ 上で行い、全百二十六の Euler 係数を比較する。二つの正則点をつないだので、表の既知成分への帰属とその一意性が従う。

## 再現

リポジトリのルートで python-flint と SymPy を用いる。アサーションを有効にして実行する。

~~~sh
python scripts/verify_fivefold_omega8_e17.py
~~~

[検証器](../scripts/verify_fivefold_omega8_e17.py) は標本と四ベクトルを再構成し、[証明書](../certificates/fivefold_omega8_e17.json) と照合する。証明書には無限小作用の二元、四ベクトルの疎な Euler 係数、非零小行列式の行・列・行列式、移送行列と移送後の疎な全係数を保存している。添字は零から始まり、係数の省略は零を表す。
