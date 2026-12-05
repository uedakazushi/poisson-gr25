# 純二表現の尽性と残るスキーム構造

2026-12-06 / v0.6

## 確定した結果と証明の所在

主原稿 `papers/sections/pure-exhaustiveness.tex` の
`thm:pure-exhaustiveness` で、被約スキームとして

\[
(\operatorname{Pois}(X)\cap W_+)_{\mathrm{red}}=\mathcal C_+,
\qquad
(\operatorname{Pois}(X)\cap W_-)_{\mathrm{red}}
=\mathcal C_-\cup\mathcal D_{20}
\]

を証明した。純＋の階数4以上は滑らかな26次元スキーム、純−の階数4以上は被約。
純＋の特異点集合は11次元の階数2族 `F^+_11`。
純−の20次元成分は既知の混合成分に真に含まれるので、
全Poisson成分の未知の部分は混合成分だけである。
全成分の尽性は混合94変数の局所問題へ進む。
純スキーム全体の被約性・原点の埋込成分はまだ決定していない。

論理と計算を次のように分けている。

- 階数4点の最大重み評価への退化、階数2の共通因子の飽和とHartogs延長、
  二次障害からの接錐sandwichは本文の証明であり、今回論理を点検した。
- `scripts/verify_pure_exhaustiveness.py` は有理数上のJacobi・軌道の階数、
  純−の19個の法方向、25個89項の二次障害、純＋の三つの階数2軌道、
  二つの階数4への変形を再計算する。今回全て実行した。
- Singular 4.4.1で純−の二次障害idealの等式 `I2=A∩N` を有理数上で実行した。
  `dim A=15`、`dim N=9`、標準基底の本数76と45、両方向のideal包含を確認した。
  基底・入力・正確な階数・非零小行列は `certificates/pure_exhaustiveness.json` に置く。
- 形式証明器による確認と先行性の最終確認は未実施。

## 二次障害から局所スキームへ移る論理

純−の模型 `q2=E14∧E15+E24∧E25` は軌道次元11、純Jacobi階数96である。
軌道方向をétaleに分離し、一次式を形式的に解くと19変数になる。
二次障害idealは、15次元線形枝 `A=(x2,x7,x12,x15)` と
9次元の絶対素枝 `N=J:(x0*x3)^∞` の交わりである。
`J` の10生成式は本文と証明書に置いた。

`C_-` の横断接錐は純次元15なので台が `V(A)` になる。
`D20` の横断接錐は純次元9であり、実際の曲線
`q2+t E11∧E13` の法接方向 `N7/2` が `V(A)` の外にある。
従って後者の接錐の**少なくとも一つの成分**が `V(N)` になる。
後者の接錐全体が `V(N)` と等しいと仮定する必要はない。
既知二成分の被約和のidealを `b`、Poissonのidealを `a` とすると、

\[
I_2\subset\operatorname{in}(a)\subset\operatorname{in}(b)
\subset A\cap N=I_2
\]

となり、完備性から `a=b` を得る。この議論には二次障害idealの根基だけでなく、
**idealそのものの等式**を使っている。
二次障害の成分数だけから一般の高次障害の消滅を推論してはいけない。

## 計算の再現

```sh
python3 scripts/verify_pure_exhaustiveness.py --singular Singular
```

入力を別に出すには

```sh
python3 scripts/verify_pure_exhaustiveness.py --singular-input /tmp/gr25-pure.sing
Singular -q /tmp/gr25-pure.sing
```

SingularがPATHにない場合、Python側の検証だけが実行され、ideal分解は未実行と明示される。
JSONの再生成には `--singular /path/to/Singular --write-certificate` を使う。
Singularの `sat` は4.4.1ではidealを返すため、`sat(...)[1]` を用いてはいけない。
コードでは返り値が明示的なリストである `sat_with_exp(...)[1]` を使う。
またSingularは `ERROR` の後も処理を続けて終了コード0を返し得るため、
専用の成功文字列だけでなく、エラー行が無いことも検査する。

## 純＋階数2スキームの残る有限計算入力

以下は再取得が難しい具体的な計算入力として保持する。
**この117変数計算は今回再実行しておらず、主原稿の定理には使っていない。**

`verify_borel_reduction.setup('pure_minus')` は、実際には `R=+1` 固有空間 `W_+` の
最高点 `q9=E15∧E25` における117座標の横断を返す。
この関数の `pure_minus` は最高重みの旧内部名であり、Cauchy固有値の符号ではない。
Jacobi方程式と全4次Pfaffian係数を課すと、以前の計算入力は次の形を予測している。

- 一次部分の階数114。
- 自由座標は `x3=a, x42=b, x104=c`。
- その他の非零置換は
  `x0=ab, x16=-a²/2, x17=a²/2, x57=-b²/2, x58=b²/2`。
- 残余方程式の線形空間の基底は `ac,bc,a²c,abc,b²c`。
- 自由座標の正次数は `3,4,4`。

これが厳密に確認されれば、最高係数開は
`G_m × A^8 × Spec C[a,b,c]/(ac,bc)` となる。
非零部分はこの開のG移動で覆われるので、階数2以下の部分スキームが非零部分で被約と分かる。
この小さい部分スキームの被約性は、全純Poissonスキームの被約性とは異なる。
原点の被約性も別に残る。
現在の優先順位は、ここを仕上げることより全Poissonの混合部分の尽性である。
