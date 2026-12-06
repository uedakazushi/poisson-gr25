# 四様体の純二次分類・半単純最高項の全補正・新三成分

2026-12-07 / v0.21

## 確定した内容と正本

証明の正本は [`papers/sections/fourfold-quadratic-classification.tex`](../papers/sections/fourfold-quadratic-classification.tex)（主原稿の `sec:fourfold-quadratic-classification`）。全次数二以下を Lie 外積部分へ制限せず、定数6＋一次16＋純二次21の全43方向を使う。全 Jacobi 二次式の線形包は90次元、純二次21方向では40次元である。

- **純二次の被約全分類**（`thm:fourfold-pure-quadratic-six`）：全 Jacobi 台は正確六成分。Gaussian `G7`（dim7）、既知トーラス固定四飽和の純二次部分（dim4が四つ）、三角 Lie 型 `T3`（dim3）で尽くされる。Pfaffian 条件を加えた以前の純二次四成分分類とは対象が異なる。
- **半単純な最高項の全低次補正**（`thm:fourfold-semisimple-lower-fibers`）：下記の共変量が半単純非零なら、五つの全パラメータ直線で fiber は一般に平行移動の `A4`、正確四共鳴点で `A5`、最高項 `Theta14` の一点では全点 Gaussian の `A8`。全 fiber は被約で、全一次16・定数6方向を保持している。
- **新しい全8次元成分が三つ**（`thm:fourfold-three-quadratic-components`）：下表の `eta0,eta1,eta2` の `G×Gm` 軌道閉包。全56方向の接次元8、`G` 軌道7、スカラー込み軌道8。一般rank4、一般に被約・滑らか。一般同型は `lambda ~ -lambda`、一般安定化群の単位成分は `Gm`（`prop:fourfold-three-quadratic-isomorphism`）。

新三成分の Jacobi・接空間・群作用・全 Pfaffian は別の担当でも独立に再計算し一致した。形式証明器・外部査読・包括的な外部新規性確認は未実施。

## 再開に必要な正規形

`Q=<ac-b²,ad-bc,bd-c²>`、`L=<a,b,-d,c>` とすると、純二次部分は

`W2 = (Lambda² Q) wedge 1  +  Q wedge Lambda² L`

と直和分解する。第一項への `SL2` 共変量 `kappa` は `Sym² C²` で、Euler 添字 `[5,14,29]` に対応する。半単純非零／冪零非零／零の三層を、群作用とスカラー倍により `Theta14`／`Theta5`／0 に正規化する。

既存のトーラス固定五座標 `[14,15,23,31,38]` で

`K=(1,-2,0,-4,-2)`、

`r0=(0,0,1,0,0), r1=(0,1,0,2,1), r2=(0,0,0,1,0), r3=(0,1,0,0,0), r4=(0,0,0,0,1)`

と置く。半単純切片は正確に五直線 `K+t ri` の被約和である。全低次補正に定数項が残る共鳴は次の四つだけである。

| i | t | 定数方向 C | 全成分 |
| ---: | ---: | --- | --- |
| 0 | 3/2 | `Theta54+Theta44/6` | 新 `C^(2)_(8,0)`、標本 `eta0=K+(3/2)r0+C` |
| 1 | 9/5 | `Theta54+Theta44/3` | 既知 `C2^oo` |
| 1 | 3 | `Theta54` | 新 `C^(2)_(8,1)`、標本 `eta1=K+3r1+C` |
| 2 | 9/2 | `Theta54+2Theta44/3` | 新 `C^(2)_(8,2)`、標本 `eta2=K+(9/2)r2+C` |

共鳴 fiber の全点は `K+t ri+c C` の一意な平行移動である。新三点の原点 Pfaffian は `-1/6,0,-2/3`。中央点も全 Pfaffian は非零で、`(a,b,c,d)=(0,1,1,0)` で値12を取る。原点の値だけで Poisson 階数を判定しない。

相互分離と既知 `C2^oo` との分離には、半単純共変量を `Theta14` に正規化した最高項を使う。残る正規化群はトーラスと Weyl 反射だけであり、非零スカラーも許した作用は五座標の第2・第5成分を交換する。四共鳴点の正規化行は交換で各々固定され、相互に異なる。既知トーラス四成分は全点 `G` 軌道≤6、最高四次の成分は次数≤2の閉条件に含まれないので、新三成分と区別できる。

## 三切片による尽性証明の要点

半単純切片は ideal そのものが五直線の素 ideal の交わりに一致する。冪零切片は13本の線形消去後、5変数7二次式へ落ち、被約台は本文の三 affine 直線 `N0,N1,N2`。最初の二つはトーラス固定飽和の実際の特殊化、第三は `T3` に入る。Jacobi ideal `J_n` と三素 ideal の交わり `R_n` について `J_n⊂R_n`, `R_n^5⊂J_n` も全係数で確認した。指定した冪零切片は非被約だが、この厚みを純二次スキーム全体の厚みとは呼ばない。

共変量零の切片は、ideal 自体が `G7`、`r1` の生成する線形 `Sym² C²`、`rho=-7/5` の `T3` の二次元冪零錐の三素 ideal の交わりに一致する。後二者の包含先は既知トーラス型と `T3` である。

全半単純 fiber の一様性は、Jacobi の定数6列・一次16列・平行移動4列の多項式行列について、非零行列式とその全根の正確階数検査で証明する。補正の最高次数を満たす一次核が平行移動像に一致するので逆平行移動で一次項を消し、残る全条件を定数核へ帰着する。`Theta14` では8変数 Gaussian 族が全一次核を張り、定数 Jacobi 写像が単射である。有限次 jet の外挿ではない。

## 未完の範囲

**一般最高次数二の全Poisson成分は正確16個と決定した**。[冪零最高項](fourfold_nilpotent_corrections.md) と [零共変量](fourfold_zero_covariant_corrections.md) の全低次fiber、Θ7の [R1全族のC3_9への包含](fourfold_R1_membership.md)、[R2/R3全局所解析](fourfold_zero_branch_membership.md) を併用する。さらに [アフィン全帰属](fourfold_affine_membership.md) で次数一以下の部分も処理し、[全33成分](fourfold_full_classification.md) の尽性へ統合する。最高項fiber・閉部分内の成分と、全Poisson成分は引き続き区別する。

参考として `e wedge h+s qA` は次数二以下・rank4の実族で、既知四次開軌道成分 `C4^oo` の二次錐模型の境界に入る。従って次数二以下の全点の包含先を、最高次数二の全成分だけへ先に限定することも避ける。この補助族は新しい全成分として加算しない。

## 再現

```bash
python3 scripts/verify_fourfold_quadratic_classification.py --singular /path/to/Singular
python3 scripts/verify_fourfold_quadratic_classification.py --components-only
```

`--write` は証明書再生成時だけ付ける。通常モードは全計算を再実行して [`certificates/fourfold_quadratic_classification.json`](../certificates/fourfold_quadratic_classification.json) と完全一致を確認する。`--components-only` は Singular を使わず、四共鳴標本の全方向計算・群作用・Pfaffian・一般同型の恒等式を再計算する。

依存は既存の SymPy・python-flint と Singular。検証に用いた版は Singular 4.4.1+ds-2。実行資産や環境固有のパスは Git に保存せず、上の `--singular` で手元の実行ファイルを指定する。本文・コード・証明書から通常の Singular 環境で再現できる。
