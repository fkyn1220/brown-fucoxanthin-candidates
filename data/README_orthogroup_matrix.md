# 全OG分布マトリクス（公開用整形、2026-12-13）

出典: `orthogroups/results/orthogroup_profiles.csv`（27,514行＋ヘッダ）。
本段で列を分離・整形したのみで、数値の再計算・改変はしていない。
整形時の検証: 行数27,514、`n_proteins`合計208,542、17種カウント合計208,542で一致
（入力218,737タンパク質のうち208,542本、95.3%がOGに割当。orthogroups/report.md）。

## ファイル

| ファイル | 内容 |
|---|---|
| `orthogroup_count_matrix_27514x17.csv` | 27,514 OG × 17種のメンバー数（カウント）＋要約列 |
| `orthogroup_presence_matrix_27514x17.csv` | 同、在不在（1/0）。カウント>0を1とした機械変換 |
| `orthogroup_members_27514_part1.tsv` 〜 `part4.tsv` | OGごとのメンバーID一覧（セミコロン区切り）。GitHubのファイルサイズ制限のため4分割。`cat orthogroup_members_27514_part*.tsv > orthogroup_members_27514.tsv` で復元できる（完全版はZenodoデータセットDOI 10.5281/zenodo.25155856 のzipにも収録） |

## 列定義（count matrix）

- `orthogroup`: OrthoFinder 2.5.5 のOG ID（OG0000000形式）
- `n_species` / `n_proteins`: OGに含まれる種数／タンパク質総数
- `n_brown`: 褐藻6種のうちメンバーを持つ種数
- `n_Aonly`: Aのみ層8種（珪藻5＋ハプト藻2＋ペラゴ藻1）のうちメンバーを持つ種数
- `n_outside`: 円外2種（ユースティグマ藻、非生産対照）のうちメンバーを持つ種数
- `hydrurus`: Hydrurus foetidus にメンバーがあるか（1/0）
- `max_len` / `median_len`: メンバー長の最大／中央値（aa）
- `oxidoreductase_fams` / `brown_oxidoreductase_fams`: 酸化還元酵素7ファミリー
  Pfam HMM（--cut_ga）ヒットのあるファミリー名（全体／褐藻メンバー内）。空欄はなし
- 以降17列: 種ごとのメンバー数。列順は褐藻6、Hydrurus、Aのみ8、円外2

17種: Ectocarpus_siliculosus, Ectocarpus_sp, Saccharina_japonica,
Saccharina_sculpera, Sargassum_hemiphyllum, Undaria_pinnatifida,
Hydrurus_foetidus, Phaeodactylum_tricornutum, Thalassiosira_pseudonana,
Fistulifera_solaris, Skeletonema_marinoi, Pseudo-nitzschia_pungens,
Isochrysis_galbana, Prymnesium_parvum, Pelagomonas_calceolata,
Microchloropsis_gaditana, Nannochloropsis_oceanica。
アセンブリは `../accessions_30species.csv` のB17 17種に対応する。
E. siliculosus は注釈版、他16種はMetaEuk統一予測（30aa未満・種内完全重複を除去）。

## 候補・除外競合の行（検証用、実測転記）

- OG0010211（第一候補）: 褐藻6種各1、他11種0、計6
- OG0012461（第二候補）: 褐藻5種（S. sculpera除く）各1、他12種0、計5
- OG0012280（第三／Supplement）: 褐藻5種（S. hemiphyllum除く）各1、他12種0、計5
- OG0010111（除外競合）: 褐藻6種各1、他11種0、計6（B17上はきれいだが30種分布でpresent 18/30のため除外）
- OG0012791（除外競合）: 褐藻5種（S. sculpera除く）各1、他12種0、計5

## 注意

- 本マトリクスはB17 17種の予測プロテオームに対するOG割当であり、
  ゲノム直接検索による30種分布判定（present/weak/absent）とは別物である。
  「0」は予測プロテオームにメンバーが割当されなかったことを意味し、
  ゲノム上の不在を証明しない。
- メンバーIDは入力FASTAのID（種名__番号形式）。配列本体は本パッケージに
  含めていない（READMEの限界参照）。
