# 計算コードの使い方

2026-12-12 / v0.63

ここには現行論文の式・証明書を再構成する検証器と共通演算を置く。リポジトリ直下から実行する。環境と生成・照合の規則は [再現手順](../REPRODUCIBILITY.md) を最初に読む。

| 主題 | コードの名前 | コマンドと検証範囲 |
| --- | --- | --- |
| 全点の G/H 同型とウェイト直線 | `verify_intrinsic_orbit_action.py`、`verify_intrinsic_orbit_test.py`、`verify_intrinsic_weight_lines.py` | [判定と再現手順](../docs/reproduction/intrinsic-orbits.md) |
| 四様体 | `verify_fourfold_*`、`verify_intrinsic_fourfold.py`、`verify_intrinsic_reduction.py` | [四様体](../docs/reproduction/fourfold.md) |
| 五様体 | `verify_fivefold_*`、`verify_intrinsic_fivefold.py` | [五様体](../docs/reproduction/fivefold.md) |
| 六様体 | `verify_sixfold_*`、`verify_mixed_*`、純部分・BD・Heisenberg・楕円族等 | [六様体](../docs/reproduction/sixfold.md) |
| 制限・延長 | `verify_linear_section_*`、`verify_v5_reduced_union.py` | [線形切断](../docs/reproduction/linear-sections.md) |

`polyvectors.py` は標準ライブラリによる正確な多項式・外積計算、`rational_functions.py` はFLINTによる正確な有理関数演算を提供する。検証器間のimportと `certificates/` 内の必要入力を保つため、個々のファイルだけを別ディレクトリへ移して実行しない。各課題の生成式と証明書は元のファイル名を保持する。

通常は必要な検証器だけを実行する。再生成オプションは `--write` と `--write-certificate` が混在し、Mの同型の `verify_fivefold_one_moduli.py` では通常照合に `--check` を使う。実装にない引数を一律に付けない。探索キャッシュ・作業ログ・大量の再生成出力をこのディレクトリへ追加しない。
