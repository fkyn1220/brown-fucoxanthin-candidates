# スクリプトと入力データ対応表（2026-12-13）

個別スクリプト110件の対応は `script_input_output_map.csv`
（段ディレクトリ、スクリプト、docstring／冒頭コメント由来の目的、
ソース内パス文字列の機械抽出）を参照。本書は段レベルの
入力→処理→出力の流れを示す。スクリプト本体は `scripts/` 以下に
元の相対パスを保って複写した（804KB、110件）。

**注意**: 多くのスクリプトは作業ディレクトリ
`~/workspace/carotenoid-brown-fucoxanthin/` への絶対パス前提で書かれており、
そのままでは本パッケージ単体で実行できない。再実行時はパスを読み替えること。
入出力の確定は各段reportと併読すること（CSVのpath_literalsは機械抽出で、
f-string展開・実行時生成パスを含まない）。

## 段レベルの対応（依存順）

| 段（scripts/以下） | 本数 | 主入力 | 主出力 |
|---|---:|---|---|
| gene_prediction/ , gene_prediction/b17/ | 5 | 17種ゲノム（accessions参照）、系統群別参照パネル | MetaEuk統一予測プロテオーム（B17）、回収率 |
| gene_prediction/blindspot/ | 1 | 予測プロテオーム、酸化還元酵素HMM | 盲点座位（Skeletonema等） |
| orthogroups/scripts/ | 10 | B17 17種FASTA（218,737本。E. siliculosus注釈版＋16種予測） | MMseqs2全対全→OrthoFinder 2.5.5、27,514 OG、`orthogroup_profiles.csv`（→本パッケージdata/）、不在blastx裏取り |
| ranking/scripts/ | 6 | OGプロファイル、HMMヒット | 候補ランキング初期段、ドメイン／モチーフ、構造、図 |
| locus_reprediction/scripts/ | 6 | 候補座位領域ゲノム、クエリ配列 | miniprot再構築配列（OG0012280 463–480aa等） |
| xact_screen/scripts/ | 3 | XACT参照配列、B17 | 陽性対照スクリーニング |
| validation/distribution/scripts/ | 3 | 25種ゲノム、候補クエリ | 25種分布判定・図 |
| validation/structure/scripts/ | 8 | 候補配列、AlphaFold DB／ESMFoldモデル | ポケット・空隙、重ね合わせ |
| validation/coexpression/scripts/ | 3 | 発現データ | 共発現（n=8、判定不能） |
| partner_search/partner/scripts/ | 4 | パートナー16 HMM、B17 | パートナー探索陰性 |
| partner_search/replicate/scripts/ | 8 | 独立複製5種＋30種ゲノム、候補クエリ | 30種分布判定・図 |
| audit_response/stage1_schizocladia/scripts/ | 3 | Schizocladia注釈CAN0418357.1、褐藻座位 | OG0010211拡張再構築364–408aa下限（重大訂正の起点） |
| audit_response/stage2_phylogeny/scripts/ | 3 | 候補配列、B17＋Schizocladiaプロテオーム、UniProt参照 | OG0010211／OG0012280系統樹（→sequences/tree_inputs/） |
| audit_response/stage3_sargassum | 0（空） | Sargassum予測プロテオーム、2OG HMM、SargassumゲノムGCA_062053382.1 | 代替パラログなし（HMM 10件／座位25件／候補ヒット0）。スクリプト欠落のため `stage3/` に再構成手順と再実行確認を収録 |
| audit_response/stage4_background/scripts/ | 3 | 候補訂正配列、背景群OG | 背景群漏斗（旧基準。後にstage2_background14で置換） |
| audit_response/stage5_sensitivity/scripts/ | 2 | 候補配列、シミュレーション設定 | 検出限界（旧値。後にstage5_sensitivity_pocketで置換） |
| audit_response/stage6_family_expansion/scripts/ | 2 | 拡張12 HMM、B17 | 拡張ファミリー再スクリーニング |
| audit_response/stage7_localization/scripts/ | 5 | 候補配列、ESMFoldモデル | 局在・全長構造・座標表 |
| audit_response2/stage1_funnel/scripts/ | 2 | 漏斗各段の数値 | 統合漏斗図 |
| audit_response2/stage2_background14/scripts/ | 6 | 背景群14 OG座位、候補訂正配列 | 一律基準の再構築・再採点、最終ランキング（OG0012461第二候補化の根拠） |
| audit_response2/stage3_extended_query/scripts/ | 6 | 拡張クエリ、30種ゲノム | 30種分布の拡張クエリ再確認 |
| audit_response2/stage4_og0012791/scripts/ | 4 | OG0012791候補配列、B17＋Schizocladia | 除外競合OG0012791系統樹・S. sculpera検索 |
| audit_response2/stage5_sensitivity_pocket/scripts/ | 3 | 候補配列、ESMFoldモデル | 感度シミュレーションn=100、統一ポケット定義 |
| audit_response2/stage6_reproducibility/ | 1 | stage3 report・結果ファイル | stage3再構成コマンド（未実行版。→stage3/） |
| competitor_phylogeny/og0012461/scripts/ | 6 | OG0012461再構築配列、30種ゲノム、B17＋Schizocladia | 第二候補の分布30種・系統樹・ポケット218.6 Å³ |
| competitor_phylogeny/og0010111/scripts/ | 7 | OG0010111候補配列、30種ゲノム、B17＋Schizocladia | 除外競合OG0010111の分布30種（present 18/30）・系統樹 |

## 入力データの所在

- ゲノム: 本パッケージに含めない。`accessions_30species.csv` から再取得。
- B17予測プロテオーム17種FASTA／all_proteins.faa（218,737本）:
  容量・再配布条件の判断未了のため含めない（README限界参照）。
  候補・競合の最終配列と系統樹入力は `sequences/` に収録。
- Pfam HMM: 含めない。InterPro公式から再取得（モデル版はversions.md）。
