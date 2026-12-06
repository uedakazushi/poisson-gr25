# 四様体の階数二以下：被約全尽性

2026-12-07 / v0.21

## 達成した分類

証明の正本は papers/sections/fourfold-rank-two-classification.tex、
主定理は thm:fourfold-rank-two-exhaustiveness。
全56方向のJacobiとPfaffianで定義するrank≤2スキームの**被約台**を尽くした。

| 被約rank≤2成分 | 次元 | 全Poisson空間での位置 |
| --- | ---: | --- |
| Gaussian G4=cone Gr(3,8) | 16 | 全成分 |
| C11 | 11 | 全成分。一般重複度5は既存結果 |
| D7：二重根型の定数因子 | 7 | 既知二つのrank4成分に含まれる境界 |
| B7=closure(G·{v∧z : v∈sl2}) | 7 | トーラス固定から得た四rank4成分の共通境界 |
| C7,Lie=closure(G·{e∧(h+ρz)}) | 7 | 新しい全成分。一般に被約・滑らか |
| C7,aff=closure(G·{(e−∂d)∧(h+z)}) | 7 | 新しい全成分。一般に被約・滑らか |

六つは相異なり、これ以外のrank≤2被約成分はない。
従って**全Poisson空間で一般階数2の成分は正確に四つ**、
次元は16,11,7,7である。
既に認証した一般rank4の22成分（10次元一つ、9次元二つ、8次元12個、7次元7個）と合わせ、
全Poisson成分の下界は26となる。四次開の被約尽性は完了したが、次数三以下のrank4の尽性は未決であり、総数26とは主張しない。

## 尽性を支える全補正

非Gaussian構造は次数≤2で、G3型の最高項は除外済み
（[次数上界](fourfold_rank_two_degree.md)）。
残った全ての層を次の通り解いた。

| 層 | 全構造の帰属 | 証明の入口 |
| --- | --- | --- |
| 最高二次項が零 | Gaussianまたは定数因子を持つ | [次数一以下](fourfold_affine_rank_two.md) |
| G7最高項 | GaussianまたはC11 | [G7補正](fourfold_g7_corrections.md) |
| L3最高項 | 純二次v∧zの並進、従ってB7 | [L3/T3補正](fourfold_lt_corrections.md) |
| T3最高項 | 一般はqρの並進。ρ=−3/5,1でのみ追加補正 | [L3/T3補正](fourfold_lt_corrections.md) |

G7の非例外fiberはGaussian A5。例外 rank(q)=3, U⊂Supp(q) では
A4×Spec C[s,K,J,H]/(sK,sJ,sH) となり、Gaussian A5とC11内のA7の被約和である。
L3/T3の最高項固定fiberはA4、ρ=1のみA5。これらは全schemeの等式であるが、
最高項を動かす全rank≤2スキームの厚みを決める結果ではない。

ρ=−3/5の追加は
exp(t∂a)qρ=qρ+t(3+5ρ)e∧∂a
を使う実際の退化でC7,Lie内に入る。
ρ=1の非零追加は全てC7,affの一つのG軌道に入る。
この二つを区別することで、例外値を新成分へ機械的に加算する誤りを避けられる。

## 新七次元成分の認証と一般同型

q2=e∧(h+2z) は全Jacobi接7、G軌道6、ρ方向込み7。
全ρでe,zが安定化するので飽和族次元の上界7も得られ、全成分と認証できる。
(e−∂d)∧(h+z) は全Jacobi接7、G軌道7。
最高二次項の閉SL2安定三空間で二成分を分離する。

C7,Lieの一般同型はρ一致で判定される。
最高項 r+v∧z に対する括弧同型bから 2v=ρ b(r) でρを復元できる。
一般安定化群の単位成分はGa×Gm。
C7,affは稠密G軌道を持ち、一般同型類は一つ、安定化単位成分はGa。
特殊値・境界全体の軌道分類は未決である。

Hankelコンパクト化のP4では、対応する生成冪零行列はJordan型(4,1)と(5)。
因子的零点の不在も全3-minorsのgcdで検証したので、
Corrêa–Muniz v6 §2.3/Theorem 2.6のALie(4,1,2;4)、ALie(5,2;4)へ属する。
既知のP4葉層族と、今回のY4上の全成分性・尽性の証明は区別する。
具体結果の包括的先行性は未確認。

## 再開先

四様体の未発見の**全成分**は一般rank4に限られる。
第一優先は [全22変数模型のPfaffian非零開](fourfold_rank_four_local.md) における
20既知rank4成分以外の極小素の有無。
階数2の特殊軌道・境界・冪零構造も残るが、一般rank2成分の探索を反復する必要はない。

    python scripts/verify_fourfold_affine_rank_two.py
    python scripts/verify_fourfold_g7_corrections.py
    python scripts/verify_fourfold_lt_corrections.py
    python scripts/verify_fourfold_lie_components.py

全Euler基底からの厳密有理数計算と本文の全次数・群作用の証明を併用する。
形式証明器・外部査読・全境界の非被約構造の確認とは区別する。
