# V5上のPoisson族と同変延長の障害

2026-12-06 / v0.13

## 現在の結論と確実性

固定した滑らかな埋込み `Y=V5⊂Gr(2,5)` の制限を扱う。原稿は `papers/sections/linear-section-v5-families.tex`、主結果は `thm:v5-no-equivariant-section`。既知の二成分分類（Mayanskiy, arXiv:1303.5916, §3.3, Theorem 3；Loray–Pereira–Touzet）を前提とする。以下は証明と正確な有理数計算を備えるが、帰結としての新規性は未確認。形式証明器による確認ではない。

1. Euler線形分裂のambient Jacobi idealの引戻しは、35 Plücker二次式のidealと正確に一致する。Euler liftがPoissonとなる全スキームはRat錐そのもの。Aff錐の全非零点のEuler liftは非Poissonだが、Lie作用による別のPoisson liftが存在する。
2. 内在的Jacobi二次式の空間は正確に23次元。既知の被約和の二次idealが30次元なので、nilradicalの次数2部分は正確に7次元。全nilradicalの次元・台・冪零指数を決めたわけではない。
3. RatのEuler sectionとAffのLie sectionの一次部分の差は、Affを張る3次元平面上で階数3。長さ4の交叉 `Spec C[x,y,z]/(x,y,z)^2` 上ですでに一致せず、貼り合わさらない。
4. Rat上でEuler sectionに一致する正則sectionは、被約和の原点のいかなる開近傍にも存在しない。この結論は同変性を仮定しない。ただし、Rat上のsectionを変更した場合は扱わない。
5. 被約和の原点を含むSL2安定開近傍上に、SL2同変な正則sectionは存在しない。全自然Poissonスキームでも同様。PGL2同変と同値であり、埋込みを動かす相対incidenceの零section近傍でPGL5同変sectionが存在する可能性も排除する。

全幾何点の延長可能性は維持される。任意の非同変section、任意のArtin基底上の族の延長可能性は未決。

## なぜ一次部分で十分か

二次斉次方程式で定まるambient Poisson錐に対し、原点を零へ写す正則sectionの微分は、それ自体が全target錐上の線形Poisson sectionとなる。sectionを完成環で次数展開し、Jacobiの次数2部分を取ればよい。targetの斉次idealに一次式がないことを使う。原稿 `lem:quadratic-section-linearization`。

Rat錐の原点接空間は21次元の全内在的bivector空間なので、Rat上でEuler sectionに一致するsectionの微分は全空間でEulerに固定される。EulerがAffに対して失敗することが、上の第4項を証明する。

同変問題では `W_Y^SL2=0` なので、同変sectionの原点値が零という仮定は自動である。群による平均化はJacobi条件を保存しないため、同変section不存在を非同変section不存在に拡張しない。

## 模型と全7パラメータ

`V=Sym^4 C²`、基底 `v_i=x^(4-i)y^i`、行列 `h=diag(4,2,0,-2,-4)`、`e_(i-1,i)=i`、`f_(i+1,i)=4-i`。netは

`ell0=p12-2p03, ell1=p13-8p04, ell2=p23-2p14`。

`p01=1` の6座標chartでは、Yへの制限は

`x0=-2x3, x2=-8x5, x4=x3²-4x1x5`。

商の7基底を `(p01,p02,p03,p04,p14,p24,p34)` に取り、その二次外積を辞書順に並べる。3つのellと外積したGaussian bivectorを `Theta0,...,Theta20` とする。コードの全添字は0始まり。Lie作用のベクトル場は反準同型なので、H重みの最高ベクトルはFで殺され、Eで下げる。二次外積の全体符号はこの規約に影響されない。

SL2表現 `Ud=Sym^d C²` について

`W'=U10⊕U6⊕U2`,

`K_Y=U10⊕U8⊕3U6⊕2U4⊕3U2`。

従って全同変線形分裂は `s_E+Σ(t_a kappa_a), a=0,...,6`。最高重み10への1方向、6への3方向、2への3方向をすべて含む。全ambient 252方向の制限から核60方向を再生成しており、最小twistから来る45方向だけに制限していない。

被約targetの二次idealは、35次元Plücker空間のAff平面への制限を `c²-4ab` で割った写像の核。写像の階数5、核30。全7パラメータのambient Jacobi係数をこの30次元空間で割る。

必要条件の4線形式が

`(t0,t1,t2,t3)=(-5/2,69/200,119/200,13/20)`

を強制し（係数行列式675000）、別の必要二次式がこの値で `45/2` となる。残り3パラメータはこの五式に現れない。式と最高ベクトルの正規化は原稿 `eq:v5-equivariant-five-obstructions` に記載。さらに全条件の行空間の階数は36で、7変数次数2以下の全多項式空間に一致し、定数1を与える有理係数線形結合も証明書に保持する。

## 再現

```
python3 scripts/verify_linear_section_v5_families.py
```

既存の `polyvectors.py`、`verify_linear_section_restriction.py`、`verify_mixed_pj_seventh_local.py` の正確な多項式・有理数行列演算を使用する。Python、python-flint、既存モジュールの依存が必要。有限体上のrank、数値近似、Gröbner基底には依存しない。

証明書は `certificates/linear_section_v5_families.json`。net、chart、21基底の順序、Lie sectionの座標、差のrank3、非Poisson Euler liftのJacobi係数720、表現の最高ベクトル、全7パラメータの必要方程式36本、1を与える線形結合、五式の短い矛盾を含む。`--write-certificate` は同じ計算から証明書を再生成する。

## 未決の核心と次の着手

非同変な線形分裂は `Hom(W',K_Y)` の1260パラメータを持つ。同変障害の証明から、この全問題の不可能性は従わない。原点を零へ写す非同変正則sectionの存在は、この全線形問題へ還元される。原点を非零の零fiber点へ写すsectionは別問題である。

Artin基底の任意の内在的族について「何らかのliftが存在するか」と、「指定された低次liftを延長できるか」を区別する。全余次元の非形式的滑らかさは原稿 `prop:linear-section-not-formally-smooth` にあり、零target族と非Poisson核方向を用いて指定一次liftが二次へ延びないことを示す。零target族自体には零liftがあるため、延長不能なtarget族の例ではない。

次は、全非同変分裂の二次条件をSL2型ごとに分解して不可避な障害が残るか調べるか、少変数Artin族を選び核補正60方向をすべて許した延長不能性を計算する。既存の成分ごとのsectionの失敗を、そのまま全liftの失敗と扱わない。
