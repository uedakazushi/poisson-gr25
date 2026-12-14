# 五様体の定数点 q* での正確な局所次元

2026-12-14 / v0.67

**全 Poisson 局所環も全完成環も次元18である。** 九つの平滑因子を除いた相対完成環は次元9。[定数評価を固定](fivefold_qstar_section.md)すると軌道の三方向を含めて次元10、正模型だけなら次元7である。[六超平面切断](fivefold_qstar_six_section.md)の有限加群 M′ の階数は零となる。下界は [十八次元成分](fivefold_s_zero_component.md) が与える。

## 十九次元成分の排除

1. [四方向の除外](../papers/sections/fivefold-qstar-extremes.tex)では、q* の安定化トーラスと Euler 係数次数を組み合わせる。成分上で指標が極端な方向を残す極限を取り、有限元で二対を交換する。q*+E115 と q*+E113 で全126方向の切断長を法31の積表から求めると739と796となる。標数零で局所次元19以上の点では x7,x18,x5,x17 は全て零になる。
2. [五超平面切断](../papers/sections/fivefold-qstar-five-section.tex)では、四座標を除いた正模型を法31でさらに五本で切る。商の重み6,7,8を15,15,18個の単項式で張り、その間の乗法を使って重み付き射影交叉を二曲線と純重み二の四点で覆う。二曲線上の全 Jacobi 微分から多項式環上で108個の対角項を抽出する。第一曲線のパラメータ8だけが例外で、接次元20だが、18本の切断後の長さは3となる。
3. これで全局所次元19以上に必要な長さ条件を満たす射影点はない。固有性で標数零に移すと、四座標の消滅と長さ条件を満たす正模型の部分の次元は5以下である。一方、19次元成分に定数評価10条件と軌道切断3条件を課せば次元6以上が残る。

## 限界と次の課題

この計算は全方程式に対する次元上界を与える。二曲線や特殊ファイバーの点を新しい大域成分に数えない。q* を通る十八次元成分は [定数交叉が Ω₈ の成分](fivefold_qstar_omega18.md) と [零pencilの成分](fivefold_s_zero_component.md) の [二つで尽きる](fivefold_qstar_top_exhaustion.md)。十八次元形式枝も各一つである。十七次元以下の枝の尽性、全環の正確な重複度、埋込素と冪零構造を調べる。[判別式が恒等的に消える成分](fivefold_a3b_component.md) の定数交叉には [定数捕捉条件](fivefold_constant_capture_reduction.md) を満たす点がなく、この成分は一般階数4でも q* を通らない。別の定数点 Q000 の範囲は18〜24である。

[再現手順](../docs/reproduction/fivefold.md) と二つの証明書 [極端な指標](../certificates/fivefold_qstar_extremes.json)・[五切断](../certificates/fivefold_qstar_five_section.json) を参照。
