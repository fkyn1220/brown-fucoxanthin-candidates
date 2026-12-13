# stage3（Sargassum代替パラログ）スクリプト補完・手順書（2026-12-12再構成）

`audit_response/stage3_sargassum/scripts/` は空である（2026-12-12 find/lsで確認、ファイル0件）。
本書は `audit_response/stage3_sargassum/report.md` と結果ファイル（.outヘッダ、ログ、CSV、FASTAヘッダ）から
実行コマンドを再構成したものである。**本段では再実行していない。** 再構成の確度を各手順に明記する。
同梱の `stage3_reconstructed_commands.sh` は同じ内容のシェルスクリプト版（未実行・要検証）。

## 入力（実ファイル確認済み）

| 入力 | 実ファイル | 備考 |
|---|---|---|
| Sargassum予測プロテオーム | `orthogroups/input_fasta/Sargassum_hemiphyllum.faa`（12,777タンパク質、report記載） | stage3.outヘッダのtarget databaseと一致 |
| 2OG HMM | 元は `audit_response/scratch/2OG.hmm`（.outヘッダ記載）。**scratch/ は現存しない**（2026-12-12確認）。PF03171＋PF14226の結合ファイルと推定されるが中身は未確認 | 再現時はInterPro公式から再取得して結合する（下記） |
| miniprotクエリ16配列 | `audit_response/stage3_sargassum/seqs/miniprot_queries.faa`（OG0012280褐藻5＋Sargassum HMM 2OG 10＋Schizocladia CAM9596989.1、ヘッダ確認済み） | |
| Sargassumゲノム | GCA_062053382.1（ASM62053382v1、507.05Mb、34配列）。取得後削除済み、現存しない | NCBI Datasets APIで再取得 |
| 系統樹入力54分類群 | `seqs/stage3_tree_input.faa`（候補5＋Sargassum座位25＋褐藻HMM 2OG＋Isochrysis姉妹2＋参照4、ヘッダ確認済み） | |

## 手順（再構成）

### 1. ゲノム再取得
```bash
# NCBI Datasets APIで GCA_062053382.1 のゲノムFASTAを取得（2026-12-12実施、終了後削除）
# 正確なCLI/API呼び出しは記録なし。再現例（未実行）:
datasets download genome accession GCA_062053382.1 --include genome
```

### 2. 予測プロテオームのHMM検索
```bash
hmmsearch --cut_ga \
--domtblout audit_response/stage3_sargassum/results/hmmsearch_sargassum_proteome.domtbl \
audit_response/scratch/2OG.hmm \
orthogroups/input_fasta/Sargassum_hemiphyllum.faa \
> audit_response/stage3_sargassum/results/hmmsearch_sargassum_proteome.out
# HMMER 3.4、GA cutoffs、PF03171.28（.outヘッダ確認済み）
# 結果: Sargassum 10件（PF03171 10件、うちDIOX_N 7件）→ seqs/sargassum_2og_proteome.faa
# 比較として他褐藻5種の予測プロテオームにも同条件（report記載。結果ファイルは残っていない）
```

### 3. ゲノム直接検索（標準閾値）
```bash
miniprot --outs=0.5 --outc=0.05 -p 0.5 --trans \
<Sargassum_genome.fna> \
audit_response/stage3_sargassum/seqs/miniprot_queries.faa \
> audit_response/stage3_sargassum/results/miniprot_sargassum_genome.paf
# miniprot 0.18（report記載）。ログ results/miniprot_sargassum_genome.log に
# 507,207,597 bases / 34 contigs の索引記録あり
# 結果: 自種2OGクエリ10配列→54ヒット・25座位。OG0012280クエリ6配列はヒット0件
```

### 4. 低閾値再検索（OG0012280クエリのみ）
```bash
miniprot --outs=0.1 --outc=0.01 -p 0.1 --trans \
<Sargassum_genome.fna> <OG0012280_queries_6.faa> \
> audit_response/stage3_sargassum/results/miniprot_OG0012280_sargassum_lowthresh.paf
# 結果: Saccharina japonicaクエリの12aa断片1件のみ（CM204184.1:10995466-10995502）
# クエリ6配列だけのFASTAは独立ファイルとして残っていない（miniprot_queries.faaの部分集合）
```

### 5. 座位クラスタ化
- ヒットをコンティグ・鎖・重なりでクラスタ化し25座位に集約
（`results/sargassum_2og_genomic_loci.csv`：locus、contig、start、end、strand、n_hits、queries、best_query、best_identity、best_coverage、rep_len）。
- 代表配列を `seqs/sargassum_2og_genomic_loci.faa` に出力（ヘッダ `Sarg2OGlocus01|CM204156.1:...` 形式）。
- **クラスタ化の正確な重なり基準・代表配列の作り方は記録なし（再構成不能部分）。** 再現時は基準を明示して再実装する必要がある。

### 6. DIAMOND距離確認
```bash
# 予測プロテオーム10件 vs OG0012280クエリ、--very-sensitive
# 最良 48.9bit・同一性25.7%・214aa・e=6.05e-10（小規模DBでの値）
# 実行コマンド・DB構築手順・出力ファイルは残っていない（再構成不能部分）
```

### 7. 系統解析
```bash
mafft --auto seqs/stage3_tree_input.faa > seqs/stage3_aln.faa
# MAFFT 7.525（stage3_mafft.log確認済み）。ギャップ率>50%列除去→seqs/stage3_aln_trim.faa（308aa）
# 列除去の実装（スクリプト）は記録なし
iqtree -s seqs/stage3_aln_trim.faa -m LG+F+G4 -B 1000 --prefix results/stage3
# IQ-TREE 3.1.4（stage3.log確認済み）。モデルはstage2の選択結果を固定、UFBoot 1,000
# 正確なオプション表記はログから完全には復元できない（上記は等価な再構成、未実行）
```

### 8. 触媒残基抽出
- stage2アラインメント上で *Ectocarpus*候補の His291/Asp293/His351・Arg363/Ser365 対応残基を抽出
（`results/catalytic_residues.csv`）。抽出スクリプトは記録なし。

### 9. 図
- `figures/fig_stage3_sargassum_2og_tree.{png,pdf}`。作図スクリプトは残っていない。

## 再実行していない部分・再構成不能部分（明記）

1. 本手順書・同梱スクリプトは**未実行**。数値の再現確認はしていない。
2. `audit_response/scratch/2OG.hmm` は現存せず、PF03171/PF14226の結合方法・モデル版（PF03171.28は確認済み、PF14226版は未確認）は再取得時に記録が必要。
3. 座位クラスタ化基準、DIAMOND実行詳細、ギャップ列除去・触媒残基抽出・作図の実装は記録がなく、等価再実装が必要。
4. ゲノムFASTAは削除済みのため、再現にはGCA_062053382.1の再取得（約507Mb）が前提。
5. 公開パッケージ化の際は、本手順書を `audit_response/stage3_sargassum/scripts/` へ移し、再実行して結果（10件／25座位／ヒット0件／UFBoot 80等）が一致することを確認してから「再現済み」とすること。
