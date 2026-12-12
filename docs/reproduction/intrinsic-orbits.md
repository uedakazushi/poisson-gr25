# 全点の同型判定とウェイト直線分類の再現

2026-12-12 / v0.64

[全点の判定法](../../notes/intrinsic_orbit_test.md) と [証明・次数上界](../../papers/sections/intrinsic-orbit-test.tex)、[ウェイト分類表](../../papers/sections/intrinsic-weight-lines.tex) に対応する。リポジトリ直下で [共通環境](../../REPRODUCIBILITY.md) を使う。

## 証明書を照合する

```sh
python scripts/verify_intrinsic_orbit_action.py
python scripts/verify_intrinsic_orbit_test.py
python scripts/verify_intrinsic_weight_lines.py
python scripts/verify_intrinsic_weight_ranks.py
```

各コマンドに `--write` を付けると証明書を再生成する。

- [全作用の検証器](../../scripts/verify_intrinsic_orbit_action.py) と [証明書](../../certificates/intrinsic_orbit_action.json) は引戻しの合成順、行列式補正、全 Lie 基底、中心と外部倍率を検査する。各次元で全 Euler 列をチャートの指定一点の微分行列とも照合する。全点での式は原稿の同変性と随伴公式で証明する。
- [同型の検証器](../../scripts/verify_intrinsic_orbit_test.py) と [証明書](../../certificates/intrinsic_orbit_test.json) は極大トーラス固定部分での全符号付き作用、退化例、Smith 標準形、二次対称冪の微分、一次の軌道の線形包による分離を検査する。各次元で行列式1の同型方程式を実際の行列に代入する。一般の点の大規模な Gröbner 基底計算は行っていない。六様体の零点を使った肯定・否定の例だけでこの最終判定の呼出しを試す。
- [非零ウェイトの検証器](../../scripts/verify_intrinsic_weight_lines.py) と [証明書](../../certificates/intrinsic_weight_lines.json) は全Euler基底上で置換を列挙し、29代表の全括弧と素イデアルの両包含を検査する。各ブロックで `primes` は被約成分、`intersection` は消去で得た交わりの生成元、`powers` は Jacobi イデアルに入る冪を同じ順に記録する。`stabilizer` と `transports` の符号付き番号 ±(i+1) は添字 i の基底元の正負を表す。対応する行列の順番は同型の証明書の `normalizer` と同じである。証明書生成に Singular は不要である。

[階数と大域包含先](../../notes/intrinsic_weight_ranks.md) は非零ウェイトの全29代表、53被約成分を扱う。各包含先の大域成分の認証には、各次元の本文の定理も用いる。

## 有理係数の二点を複素数上で比較する

入力は JSON とし、`n` は 4,5,6、`group` は自己同型だけなら `G`、非零倍率も許すなら `H` とする。二つの係数列 `x,y` はゼロ始まりの添字を文字列にした辞書で、値は整数または `"3/7"` の形の文字列で指定する。省略した係数は零、空辞書は零点である。

Plücker 座標を 01,02,03,04,12,13,14,23,24,34 の順とし、四様体は 03,13、五様体は 03 を除く。残るものの n−1 個の組を辞書順に番号付けする。原稿で六様体を 1 始まりにした箇所では、各 Plücker 添字から 1 を引いてから変換する。

```sh
cat > /tmp/poisson-gr25-pair.json <<'END'
{"n":6,"group":"G","x":{"7":1,"21":2},"y":{"7":6,"21":3}}
END
python scripts/verify_intrinsic_orbit_test.py --compare /tmp/poisson-gr25-pair.json
```

この例は二座標の交換と指標値3で同型になる。y を `{"7":1,"21":3}` にすると全正規化群を調べても同型でない。四様体では `{"n":4,"group":"G","x":{"23":1},"y":{"23":2}}` が非同型で、group を H にすると同型となる。

入力の Jacobi 条件を先に調べる。行列の証人がある場合は `g` に V 上の 5×5 行列を行のリストで、H の倍率は `s` に入れる。無指定の行列は単位行列、無指定の倍率は1である。指定した証人の不成立は入力エラーとして報告する。別の証人が存在しないことまでは意味しない。

- `yes` は同型、`no` は非同型である。指標の冪根は複素数上で存在すればよく、有理数上の同型判定にはならない。
- `undecided` は指定した範囲の計算では判定できなかったことを示す。二点とも標準対角トーラスの固有ベクトルのときは必ず有限比較で判定する。
- `--degree 2` で二次までの線形包を検査する。既定値は1である。一般の係数では次数2でも大きくなり得る。
- `--complete` を付けると、未判定の場合に行列式1での同型方程式を Gröbner 基底で判定する。H では倍率の逆元も未知数に加える。任意の有限型の有理入力に対する理論上の停止と、現実の計算環境での完走は区別する。一様な理論上界までの対称冪の構築は推奨しない。
