# q* で評価ファイバーが最大となる成分

2026-12-14 / v0.71

[定理と証明](../papers/sections/fivefold-qstar-max-fiber.tex) により、**全正模型の七次元成分は二つで尽きる**。重み一の軌道三方向を戻すと、q* の評価ファイバーにおける十次元成分に対応する。

| 復元像を含む大域成分 | 定数交叉 | 正模型の七次元成分 | 評価ファイバー |
| --- | --- | --- | --- |
| [第一 E 型の16次元成分](fivefold_e_zero_constants.md) | Ξ₆ | [B_E ≅ A⁷](fivefold_qstar_thirteen.md) | A¹⁰ |
| [第二の18次元成分](fivefold_qstar_dim18_fiber.md) | Ω₈ | B_Ω ≅ A⁷ | A¹⁰ |

各行で大域成分の q* での完成は整域である。第一 E 型はこの点で滑らかである。全正模型では [六次元成分13個](fivefold_qstar_thirteen.md) も尽くされ、五次元以下の成分、埋込素、頂点での非被約構造の決定が残る。個別の大域成分では [Cᶻ₁₈ の特殊評価](fivefold_z_special_fiber.md) のように次元の違う二つの被約成分を持つ場合がある。

## 七次元成分を検出する六切断

1. [六切断](fivefold_qstar_six_section.md) を七次元の重み付き錐に課す。非零点を数体上で取り、重み作用で整な代表を選んで法31に還元する。
2. 復元した点では、全126変数のうち正模型を与える113方向で調べる。曲線の非零有限パラメータでは多項式行操作により切断後の三次単項式が全て消える。残りの点では接次元と局所切断で七次元以上が可能な点を二つに絞る。
3. 第一 pencil では接次元7、曲線のパラメータ零では六切断後の次数零から三の次元列が (1,4,6,1) である。混標数局所環の八次元素商の一意性を使い、各点で水平閉包を既知成分と比較する。

## 17次元成分への適用

q* を通る17次元成分は、評価像が次元8以上で、q* での評価ファイバーの次元は7、8、9のいずれかである。[既知の二成分](fivefold_seventeen_evaluation.md) が順に7と8を、[第三 pencil の成分](../papers/sections/fivefold-qstar-pencils.tex) が9を実現する。

ファイバー次元9で第三 pencil の成分とは異なる場合、P₁₁₃、P₁₁₅ の少なくとも一方を含む。トーラス極限に加え、[五切断](fivefold_qstar_five_section.md) の第一曲線では113方向の正則性、第二曲線では126方向の接次元と十六切断を使う。第一曲線への特殊化が起こると、六次元の部分が B_Ω に含まれ、定数への軌道微分の階数と矛盾する。両極端点で重複度の上界を使うと、[ファイバー次元9の二成分の尽性](fivefold_qstar_fifth.md) が得られる。

全定数空間を含む17次元成分の検査は [一般三切断](fivefold_general_three_section.md) による。特殊ファイバーの次元だけで一般の評価像は確定しない。

[検証器](../scripts/verify_fivefold_qstar_max_fiber.py) と [証明書](../certificates/fivefold_qstar_max_fiber.json) の照合にはリポジトリ直下で次を実行する。

    OPENBLAS_NUM_THREADS=1 python scripts/verify_fivefold_qstar_max_fiber.py
