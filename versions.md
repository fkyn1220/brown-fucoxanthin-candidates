# バージョン一覧（最終版、2026-12-13）

土台: `audit_response2/stage6_reproducibility/versions.md`（2026-12-12）。
本版では実環境（tools/env-predict、tools/env-ortho25、tools/env-miniprot の
conda-meta および各バイナリの --version、システムPython/pip）を
2026-12-13に実測して転記し、旧版で「未確認」だったMMseqs2版等を確定した。
確認できないものは未確認のまま明記する（推測で埋めない）。

| ツール／資源 | バージョン・条件 | 用途 | 出典・確認方法 |
|---|---|---|---|
| MetaEuk | 7.bba0d80、感度4.0、系統群別参照パネル、leave-one-out | B17統一遺伝子予測（E. siliculosusは注釈版が主解析） | env-predict conda-meta＋`metaeuk version`実測2026-12-13 |
| MMseqs2 | **20.ae60e**、感度5.7、max-seqs 50、e≤0.001、種ごとに分割実行 | OrthoFinder全対全検索の置換（5,871,970ヒット） | env-predict／env-ortho25 conda-meta＋`mmseqs version`実測2026-12-13（旧版未確認→確定） |
| OrthoFinder | 2.5.5（3.2は起動バグで不使用）、MCL inflation 1.5 | オルソグループ（27,514 OG） | env-ortho25 conda-meta実測 |
| MCL | 22.282 | OrthoFinder内クラスタリング | env-ortho25 conda-meta実測 |
| DIAMOND | 2.2.9、blastp --very-sensitive（e≤1e-5等）、blastx e≤1e-5（不在裏取り、20kb断片化ゲノム） | 相同性検索・不在裏取り | 両env conda-meta＋`diamond version`実測 |
| HMMER | 3.4、hmmscan/hmmsearch --cut_ga（緩和検索は -E 0.01 --domE 0.01） | Pfamドメイン判定 | env-predict conda-meta実測。stage3再実行でも3.4で一致（stage3/参照） |
| Pfam HMM | InterPro公式HMMから取得。既存7＋パートナー16＋拡張12ファミリー（2026-12-12取得）。**Pfamリリース番号は未確認**。個別モデル版の実例: PF03171.28、PF14226.14、PF01494.27、PF04116.21、PF00743.26、PF00067.28、PF00355.34（oxidoreductase7.hmm実測2026-12-13） | ドメインスクリーニング | partner_search/partner、audit stage6 report、HMMファイル実測 |
| miniprot | 0.18（0.18-r281）、--outs=0.5 --outc=0.05 -p 0.5 --trans（低閾値 --outs=0.1 --outc=0.01 -p 0.1） | 座位再予測・ゲノム直接検索 | env-miniprot conda-meta＋`miniprot --version`実測 |
| MAFFT | 7.525、--auto、ギャップ率>50%列除去（自作処理） | アラインメント | env-ortho25 conda-meta実測。stage3再実行はstage3/参照（長さ不一致・同一スプリット） |
| IQ-TREE | 3.1.4、LG+F+G4、UFBoot 1,000 | 候補・競合系統樹 | env-ortho25 conda-meta実測 |
| BLAST+ | 2.17.0 | tblastn補助指標等 | env-ortho25 conda-meta実測（旧版未記載→追加） |
| FastTree | 2.2.0 | env-ortho25同梱（OrthoFinder依存。主解析での直接使用は未確認） | env-ortho25 conda-meta実測 |
| NCBI Datasets CLI | 18.42.0（各段report記載、2026-12-12取得）。実バイナリは現環境に残っておらず再測不可 | ゲノム・注釈取得 | validation/distribution、partner_search/replicate report |
| NCBI eutils efetch | バージョン概念なし。取得日2026-12-12 | 座位領域・GFF取得 | audit stage1、locus_reprediction report |
| UniProt Swiss-Prot | 576,073本、2026-12-12取得。**リリース番号は未確認** | 最近傍・既知機能参照 | audit stage1・2 report |
| AlphaFold DB | v6 PDB/PAE（旧272aaモデル D8LE88、463aa D7FSN7）。拡張408aaモデルは存在しない（2026-12-12 API確認） | 構造（旧モデル） | validation、audit stage7 report |
| ESMFold API | api.esmatlas.com、上限400aa。**モデル版は未確認** | 全長近似構造・ポケット | audit stage1・7、competitor og0012461 report |
| Foldseek | ウェブAPI、PDB100、3Di+AA。**バージョン未確認** | 構造検索 | validation/structure report |
| TargetP / SignalP / DeepLoc | 導入不可のため未使用。較正済みヒューリスティックで代替 | 局在予測 | audit stage7 report |
| Python | システム 3.12.3／env-predict 3.14.10／env-ortho25 3.15.2 が併存。**段ごとの使用インタプリタは未確認** | 集計・図・各段スクリプト | 2026-12-13実測（python3 --version、各conda-meta） |
| Pythonライブラリ | システムpip実測: numpy 1.26.4、scipy 1.11.4、matplotlib 3.6.3、pandas 2.1.4、openpyxl 3.1.2。env側実測: numpy 2.5.5（両env）、scipy 1.18.1（env-ortho25）、biopython 1.88（env-predict） | 集計・図 | 2026-12-13実測。スクリプトimport集計ではmatplotlib・scipy・numpyが主 |
| AUGUSTUS | env-predict作成指定は3.5.0、実測conda-metaは3.1。主解析では不使用 | （比較検討のみ） | conda-meta/history＋実測 |
| micromamba | 環境作成に使用（conda 3.8.0とhistoryに記録） | 環境構築 | 各env conda-meta/history |

## 環境構成の実態

- 元解析は単一環境ではなく、tools/env-predict（MetaEuk/MMseqs2/DIAMOND/HMMER）、
  tools/env-ortho25（OrthoFinder/MAFFT/IQ-TREE/DIAMOND/BLAST+）、
  tools/env-miniprot（miniprot）の3環境＋システムPythonに分散していた。
- `environment.yml` はこの実測版を1ファイルに束ねた公開用定義であり、
  元解析のロックファイルではない。単一環境としての解決可否は未検証。
- ウェブAPI依存（ESMFold、Foldseek、AlphaFold DB、InterPro、NCBI、UniProt）は
  取得日2026-12-12を版の代替として記録する。
