#!/usr/bin/env bash
# stage3 Sargassum代替パラログ — 再構成コマンド（2026-12-12、audit_response2/stage6_reproducibility）
#
# audit_response/stage3_sargassum/report.md と結果ファイルから再構成したもので、
# 本スクリプトは実行・検証されていない。再実行時は結果（HMM 10件／ゲノム座位25件／
# OG0012280クエリ標準閾値ヒット0件・低閾値12aa断片1件／候補単系統UFBoot 80）の一致を確認すること。
# 詳細と再構成不能部分は stage3_reconstruction.md を参照。
set -euo pipefail

ROOT="${ROOT:-$HOME/workspace/carotenoid-brown-fucoxanthin}"
S3="$ROOT/audit_response/stage3_sargassum"
GENOME="${GENOME:?set GENOME to re-fetched GCA_062053382.1 genome FASTA (deleted after original run)}"
HMM_2OG="${HMM_2OG:?set HMM_2OG to PF03171+PF14226 combined HMM (original audit_response/scratch/2OG.hmm no longer exists; re-fetch from InterPro)}"

# 1. ゲノム再取得（例。元の正確な呼び出しは記録なし）
# datasets download genome accession GCA_062053382.1 --include genome

# 2. 予測プロテオームHMM検索（HMMER 3.4、--cut_ga。.outヘッダで裏付けあり）
hmmsearch --cut_ga \
--domtblout "$S3/results/hmmsearch_sargassum_proteome.domtbl" \
"$HMM_2OG" \
"$ROOT/orthogroups/input_fasta/Sargassum_hemiphyllum.faa" \
> "$S3/results/hmmsearch_sargassum_proteome.out"

# 3. ゲノム直接検索・標準閾値（miniprot 0.18、クエリ16配列）
miniprot --outs=0.5 --outc=0.05 -p 0.5 --trans \
"$GENOME" "$S3/seqs/miniprot_queries.faa" \
> "$S3/results/miniprot_sargassum_genome.paf" \
2> "$S3/results/miniprot_sargassum_genome.log"

# 4. 低閾値再検索（OG0012280クエリ6配列のみ。部分集合FASTAは要作成）
# miniprot --outs=0.1 --outc=0.01 -p 0.1 --trans \
# "$GENOME" <OG0012280_queries_6.faa> \
# > "$S3/results/miniprot_OG0012280_sargassum_lowthresh.paf"

# 5. 座位クラスタ化（25座位）— 実装記録なし。要再実装（基準を明示すること）
# 出力: results/sargassum_2og_genomic_loci.csv, seqs/sargassum_2og_genomic_loci.faa

# 6. DIAMOND距離確認（--very-sensitive）— 実行詳細・出力ファイル記録なし

# 7. 系統解析（MAFFT 7.525 --auto、ギャップ率>50%列除去、IQ-TREE 3.1.4 LG+F+G4 UFBoot 1000）
mafft --auto "$S3/seqs/stage3_tree_input.faa" > "$S3/seqs/stage3_aln.faa"
# 列除去（308aa）の実装は記録なし → seqs/stage3_aln_trim.faa
iqtree -s "$S3/seqs/stage3_aln_trim.faa" -m LG+F+G4 -B 1000 --prefix "$S3/results/stage3"

# 8. 触媒残基抽出（His291/Asp293/His351, Arg363/Ser365対応位置）— 実装記録なし
# 出力: results/catalytic_residues.csv
