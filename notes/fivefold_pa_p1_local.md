# p_a の対角 P1：S3 と一般被約14成分の全局所接続

2026-12-14 / v0.66

証明の正本は [主原稿の対応節](../papers/sections/fivefold-pa-p1-local.tex)、定理 `thm:fivefold-pa-p1-full-ring`。
このノートの `P1^a` は [十曲線](fivefold_qstar_open_rays.md) の **p_a 側の対角 P1** の非零点であり、
[既存の P1](fivefold_p1_complete_local.md)（b*側、H軌道14次元）とは異なる。

## 確定した結論

全126方向で `T/G/H=16/13/13`。十三平滑軌道因子を除いた全環は

```text
C[[u,v,w]]/(u*v,u^2*w).
```

全通過被約大域成分は正確に `C15^(S,3)` と `C14^(q,3)` の二つで、
各成分の完成全体はそれぞれ正則15次元・正則14次元の一枝である。
通常のscheme交叉は13次元H軌道に沿って被約かつ正則となる。
既知二成分の接続の決定であり、全大域成分数の[下界](topics/fivefold.md)を増やさない。

| 対象 | 結論 |
|---|---|
| 全環 | 次元15・接次元16・深さ14・Hilbert–Samuel重複度1 |
| 全準素分解 | `(uv,u²w)=(u)∩(v,w)∩(v,u²)` |
| 最小素 | `(u)` はS3、`(v,w)` は一般被約14成分 |
| 埋込素 | `(u,v)`、14次元の支持 |
| nilradical | `(uw)`、平方零、消滅ideal `(u,v)` |
| nilの加群構造 | 13平滑因子とw軸を合わせた14次元支持上自由階数1 |
| 被約二成分の交叉 | `(u,v,w)`、正則13次元 |

## 全環を決定する入力

全三法を `x0,x1,x2` とすると、トーラス重みは `(-1,1,-1)`。
全Jacobi微分の110像方向を消去し、三次までの全ideal倍を閉じると、真の初期関係

```text
x2*(x0-2*x2),  x1*(x0^2-4*x2^2)
```

を得る。`u0=x0-2x2, v0=x2, w0=x1` では必要idealは `(u0v0,u0²w0)`。
この必要idealの最高次元平面は一般長1であり、S3の実在による次元下界と合わせると
全重複度1になる。被約S3の完成はexcellenceによりunmixedで、Samuelの重複度1判定から正則である。

正方向の全切片は `P1^a+wN1` というPoisson直線で、

```text
N1=3E36+2E37-2E39+E46-E48+E50+E115.
```

w=1は旧b*側P1に全係数で一致する。全非零wは同じH軌道であり、全接次元16。
負方向の全切片は `C[[x,y]]/(xy-2y²)`。
全Euler重みが−3以上なので有限消去は正確に停止し、全Jacobi再代入で検証する。
y=0の全三次曲線は一般に `T=G=H=14` となり、
明示的なω保存行列（det=4）で既存代表r3へ全Euler共役となる。
従ってこの曲線は `C14^(q,3)` に属する。

## jetからの外挿を避ける全ideal認識

S3正則曲面を同変座標 `u=0` で表し、真の二次関係を `uv` に直す。
正軸は重みの符号から `(u,v)=0`、負の14曲線は `(v,w)=0` となる。
任意の真の関係 `F=uH` に対して、正軸上の全接次元16から
`∂uF(0,0,w)=H(0,0,w)=0` を得る。従って

```text
I ⊂ (u²,uv)∩(v,w) = (uv,u²w).
```

真の二次・三次関係が右辺の最小生成元を張るのでNakayamaにより等号となる。
これは旧P1の抽象局所環の準素idealを現在の座標へそのまま移した議論でも、
有限jetの安定性から全idealを推測した議論でもない。

## 一次資料と確認範囲

Samuel, *La notion de multiplicité en algèbre et en géométrie algébrique*,
J. Math. Pures Appl. (9) 30 (1951), 159–274, Chapitre II, Théorème 7, p.189。
[一次本文](https://www.numdam.org/item/JMPA_1951_9_30__159_0.pdf) の同判定と証明を2026-12-11に確認した。
古い用語のéquidimensionnelを、現在の単なる被約台の等次元性と混同しない。
ここで適用するのは被約かつ等次元な完成であり、埋込素のある全Poisson環ではない。
具体的な局所環・大域成分帰属は本稿の結果で、包括的な先行性は未確認である。

```sh
python scripts/verify_fivefold_pa_p1_local.py --write
python scripts/verify_fivefold_pa_p1_local.py
```

Python、SymPy、python-flintを使用する。必要入力はmainの証明書とスクリプトのみ。
全126微分、両軸の全Jacobi、全共役、全三次ideal倍、準素交叉を有理数上で検証する。
証明書生成と通常照合、独立点検、組版・保存の実際の状態は `REPRODUCIBILITY.md` に従う。
形式証明器・外部査読は未実施。

## 残る問題

p_a,p_oの通過大域成分と被約形式枝は[正確七つ](fivefold_pa_rays.md)である。
全非被約環の準素構造は未決である。
