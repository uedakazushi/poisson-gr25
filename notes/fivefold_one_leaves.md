# k=1 の L/V 開軌道：全有理中心・有理葉・双有理分離

2026-12-08 / v0.32

## 結論と確実性

`C^{1,L}_{15}` と `C^{1,V}_{15}` の認証済み稠密 H 軌道では、ともに全有理中心が `C(h)` で、一般葉の閉包が有理四様体となる。L 型は明示開部分で `A1 × Gm^4` の対数積となる。V 型は各 h ファイバーが A4 の非空主開部分となり、有理 Darboux 対 `{f,g}=1` を持つ。L 型にはそのような対がないため、二つの一般構造は双有理 Poisson 同型でもない。

これは原稿の証明と、全 Euler 模型からの厳密な有理恒等式検証による。中心元一個の発見だけから全中心を推測していない。全中心の証明では `C(Y5)=C(h)(z1,z2,z3,z4)` と相対 Poisson 行列の可逆性を使う。形式証明器は使っていない。新しい明示的標準形の新規性を包括的な先行研究調査で確定したものではない。対数 Poisson 体の Darboux 対不存在には既知の Goodearl–Launois の結果があり、原稿ではその適用と本例の定数項証明を示す。

証明の正本は主原稿の `sec:fivefold-one-leaves`、中心と葉は `thm:fivefold-one-leaves`、全中心の基準は `lem:fivefold-one-full-centre`。ここでは再開に必要な座標と未解決部分をまとめる。

## 入力と依存

- [正重み全六枝と新三成分](fivefold_one_positive.md)：L/V の実標本、全 Jacobi、一般 rank 4、全接 15、G/H 軌道 14/15、稠密 H 軌道。
- [L/V の全安定化とスカラー同型](fivefold_one_stabilizers.md)：実際のシンプレクティック変換 `Q_L,Q_V` と、全126 Euler 座標による簡約。
- 入力証明書 `certificates/fivefold_one_stabilizers.json` の `representatives.flat/veronese` に `symplectic_change_of_basis` と `canonical_Euler_coordinates` がある。
- ここでの `Pi_L=(Q_L^*p_L)/sqrt(2)`, `Pi_V=Q_V^*p_V`。非零スカラー倍は中心、葉、Darboux 対の存在の結論を変えない。

## L：対数積と全ての表示ファイバー

簡約チャート `(a,b,c,d,e)` で `kappa=16sqrt(2)` とする。

\[
t=(c+2a)/b,\qquad F=\kappa a+de,\qquad
h=(2d^2-tde+e^2)/a-\kappa t.
\]

座標 `(h,x,y,delta,z)=(h,a,bF/d^2,d,F)` の非零括弧は

\[
\{x,y\}=2xy,\qquad\{\delta,z\}=-\delta z
\]

のみ。逆写像は

\[
a=x,\quad d=\delta,\quad e=(z-\kappa x)/\delta,\quad
b=y\delta^2/z,\quad
t=(2\delta^2+e^2-xh)/z,\quad c=bt-2x.
\]

従って `U_L={a*b*d*F !=0}` は正確に `A1_h × Gm^4` であり、相対行列式は `4*x^2*y^2*delta^2*z^2`。全ての `h=eta` の表示ファイバーが一枚の Gm^4 葉である。

中心を係数体とする反復 Laurent 級数で、対数括弧の定数項は常に零なので `{f,g}=1` は不可能。この点は葉の有理性と区別する。有理な葉を持っていても、標準加法的シンプレクティック体と有理同型になるとは限らない。

## V：有理ファイバーと一つの Darboux 対

簡約チャートで

\[
t=a/c,\quad v=(d-t)/e,\quad D=v^2-t,\quad
h=((d-t)^2-te^2)/(c+1)+16t-t^2
\]

と置く。`N=h-16t+t^2` を使うと

\[
c=e^2D/N-1,\qquad a=tc,\qquad d=t+ve
\]

が逆写像であり、`(h,t,v,e,b)` が有理座標となる。
元の `U_V={c*(c+1)*e*D !=0}` は、座標空間の

\[
eD N(e^2D-N)\ne0
\]

と同型である。相対座標 `(t,v,e,b)` の非零括弧は

\[
\{t,v\}=D,\quad\{t,e\}=-ve,\quad
\{v,e\}=e((8-t)D/N-1/2),\quad\{e,b\}=-ce/2.
\]

相対行列式は `D^2*c^2*e^2/4`。各 `h=eta` の表示ファイバーは A4 の非空主開部分なので、滑らか、既約、複素位相でも連結であり、一枚の葉になる。除外多項式が全ての eta で非零であることは `e^3*t^2*v^4` の係数が 1 であることからも分かる。

`{v,D}=D` なので

\[
\{D,-v/D\}=1.
\]

この対は元の関数体の中にあり、平方根を加えた被覆上だけの対ではない。

中間の三変数表示 `w=e^2/(c+1)` は再計算に有用である：

\[
\{t,v\}=v^2-t,\quad\{t,w\}=-2vw,\quad
\{v,w\}=16-2t-w,\quad h=w(v^2-t)+16t-t^2.
\]

`(d-t)/sqrt(c+1), e/sqrt(c+1)` は b と可換になるが、平方根を要する。これを根拠として元の関数体に二つの完全に分離した有理 Darboux 対が存在すると主張しない。今回必要な全中心、葉の有理性、L/V の分離は上記の有理座標だけで証明済みである。

## 計算の再現

```bash
python scripts/verify_fivefold_one_stabilizers.py
python scripts/verify_fivefold_one_leaves.py
```

後者は入力の基底変換を全126 Euler 座標で再検証し、内在的全 Jacobi 恒等式、二つの座標変換と両向きの逆写像、全括弧、行列式、V の Darboux 恒等式を厳密に検証する。係数体は `Q(sqrt(2))`。結果は `certificates/fivefold_one_leaves.json`。全中心と連結性は原稿の証明に依存する。証明書の再生成は `--write` を付ける。

## 次に残る対象

表示開部分を除外する因子と射影境界上の葉、L/V 成分の稠密 H 軌道の補集合にある特殊構造は未分類である。一般葉の閉包の有理性を、全特殊葉の滑らかさや射影閉包の滑らかさへ拡張しない。V の有理 Darboux 対一個から全有理シンプレクティック直積表示を推測しない。

M16 の一般中心・葉は別の四パラメータ族の問題であり、本ノートの L/V の式をそのまま適用しない。
