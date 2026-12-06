# 四様体の純三次分類と九次元全成分

2026-12-07 / v0.22。証明の正本は [公表節](../papers/sections/fourfold-cubic-classification.tex)、節 `sec:fourfold-cubic-classification`。

## 確定した内容

純三次12方向に全Jacobi条件を課した被約台は正確三成分（`thm:fourfold-pure-cubic-three`）。

| 純三次成分 | 次元 | 定義・全空間での帰属 |
| --- | ---: | --- |
| G6 | 6 | 3×4行列のrank≤1錐、Gaussian |
| B5 | 5 | SL2·span(Θ0,Θ2,Θ6,Θ11)の閉包、既知C10内 |
| B4 | 4 | SL2·span(q+,q−)の閉包、q+=Θ2−Θ6、q−=Θ12−Θ28 |

全Jacobi8式のidealをIとする。B5/B4の素idealは、実際の多項式像のグラフから消去して生成する。三素の交わりRに対してI⊂R、RのIによる59非零剰余生成元の各三乗がIに入る。従って√I=R。各生成元の三乗零からnilradical全体の三乗零は主張しない。I≠Rで、純三次scheme自体は非被約。生成元のある平方も非零である。

この純部分の三成分は全Poisson成分ではなく、全成分数へ加算しない。

## 新しい全九次元成分 E9

```
q = Theta2 - Theta6 + Theta12 - Theta28
beta = Theta1 + q
E9 = closure((G × Gm) · beta)
```

`thm:fourfold-cubic-nine-component` と `prop:fourfold-cubic-nine-isomorphism`。

- betaで全Jacobi階数47、全接9、G軌道8、H軌道9。全スキームで正則な九次元全成分。
- qでも全接9、G軌道8。Theta1方向を加えた実族が9次元で、qもE9の滑らかな境界点。
- 一般Poisson階数4、全一般安定化群μ3。一般同型はλ beta~μ beta iff μ=±λ。
- 既知唯一の九次元全成分D_Cは四次開で三次残余が零である。E9では非零なので別成分。他の既知成分とは次元で分離。
- 最高三次項qを固定した全低次補正fiberはA4、全て実際の平行移動。次数0/1/2の[q,−]の階数6/16/17により、唯一並進で二次項を除いた後、一次・定数項も強制的に零となる。この結論はB4の稠密Levi軌道全体で成立。

四次の全模型への正規化は(a,d)方向に(−1,+1)だけ並進する。三次残余はx=(0,2,0,0,0,0,0,−2)、従って

```
P=2uv(u³−v³), L=0,
A=u⁶+6u³v³+v⁶, T=−(4/5)uv.
```

Pの五根{0,∞,1,ω,ω²}のPGL2安定化はD3。全60通りの三点像をQ(√−3)上で点検し、z↦ω^k z、z↦ω^k/zの六つだけと確認する。SL2持上げのP固有値の平方は回転で1、反転で−1。四次最高係数との両立からG安定化は三回転のみとなり、全体スカラーの同型条件は±となる。Hの有限安定化とGの安定化を混同しない。

## 残る三次問題

B4の稠密軌道上の補正に加え、B5の幾何的一般点の全fiberも `A4 × Spec K[epsilon]/(epsilon²)` と決定した（`prop:fourfold-cubic-b5-generic-fiber`）。

```
q_t = Theta0+t(Theta2+Theta6)+Theta11
N_t = -t Theta5+t Theta8+3 Theta9-Theta14-Theta15+3t Theta16
```

全パラメータで[q_t,N_t]=0。t=2でLevi四方向+dtの階数5、二次核が並進四方向+N_tの五方向となること、一次・定数Jacobi写像が単射であること、一次Jacobi像に[N_t,N_t]を加えた階数17を確認する。従ってQ(t)上でも同じ階数を持ち、二次補正をuN_tへ正規化した全方程式はu²=0、一次・定数補正零に等しい。一般点の全fiberの結論であり、有限jetからの推論ではない。被約補正はC10内。

B4の全境界・B5の全特殊値の低次補正は [全非Gaussian三次分類](fourfold_cubic_boundary.md)、Gaussian G6の全チャート・五例外の補正は [全Gaussian三次fiber](fourfold_gaussian_cubic_fibers.md) で決定した。純三次分類にこれらの全43補正方向の結果を組み合わせ、最高次数三の全点の帰属を得る。一般最高次数三の全成分は9,8,8,7,7の正確五つである。

B5ではPfaffian=(BE+CD)Q0³、純元をBΘ0+CΘ2+DΘ6+EΘ11と表す。f作用でC−Dを調整し、E≠0ではBをB−(C−D)²/(4E)へ移す。C+Dはこの作用で不変であり、その零・非零を分ける。Θ0+Θ11では並進像が3次元、一般のC+D≠0では4次元となるので、一般fiberをこの点だけで代用しない。Θ0+Θ11の二次補正核は5次元、一次・定数補正核は零。これらは全fiberの分解を与えるものではない。

## 再現と確実性

```
python scripts/verify_fourfold_cubic_classification.py --singular /path/to/Singular
```

証明書再生成時のみ `--write`。SymPy、既存Euler/Schouten実装、Singular 4.4.1を用いる。全8式、両像のグラフ消去、三素交叉と各生成元の三乗所属、全56方向のJacobi、群作用、五根の全射影対称性を毎回再計算する。巨大なGröbner出力は保存しない。証明書には小さい多項式写像、入力ハッシュ、独立方向と検証結果を保持する。本文の幾何的素性・次元・形式的消去論証を計算と併用する。形式証明器・外部査読・包括的な先行性確認は未実施。
