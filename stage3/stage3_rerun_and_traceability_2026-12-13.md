# stage3 再実行確認と追跡可能性記録（2026-12-13）

対象: `audit_response/stage3_sargassum/`（Sargassum代替パラログ。
scripts/が空だったため `stage3_reconstruction.md` /
`stage3_reconstructed_commands.sh` で手順を再構成済み）。
本書は最終監査P0「stage3再実行確認」への対応記録である。

## 方針と理由（完全再実行しなかった部分）

完全再実行のうち、Sargassumゲノム直接検索（miniprot標準・低閾値）は
ゲノムFASTA（GCA_062053382.1、507,207,597 bases、34 contigs）が
検索後削除済みで、約507Mbの再取得と再索引（元ログ実測: 実時間91.646秒、
ピークRSS 3.795GB）を要する。本段ではこの部分を完全再実行せず、
**入力・出力・チェックサム・実行コマンドの追跡可能性確認で代替**した。
一方、現存入力で実行できる部分（HMM検索、MAFFT、列除去、IQ-TREE）は
実際に再実行して数値一致を確認した。

## 実再実行した部分（2026-12-13）

### 1. 予測プロテオームHMM検索 — 完全一致

元の `audit_response/scratch/2OG.hmm` は現存しないため、
`orthogroups/results/oxidoreductase7.hmm` から PF03171.28（2OG-FeII_Oxy）と
PF14226.14（DIOX_N）の2モデルを抽出して再構成した
（`2OG_PF03171.28_PF14226.14_reconstructed.hmm` として本フォルダに収録。
元の .out ヘッダの PF03171.28 と一致）。

```
tools/env-predict/bin/hmmsearch --cut_ga \
  --domtblout hmmsearch_rerun_2026-12-13.domtbl \
  2OG_PF03171.28_PF14226.14_reconstructed.hmm \
  orthogroups/input_fasta/Sargassum_hemiphyllum.faa
# HMMER 3.4
```

結果: コメント行を除くdomtblが元
`results/hmmsearch_sargassum_proteome.domtbl` と**完全一致**。
PF03171ヒット10タンパク質、うちDIOX_Nも持つもの7件（元reportと一致）。

### 2. MAFFT＋列除去＋IQ-TREE — 同一スプリット、UFBoot 88（元80）

```
tools/env-ortho25/bin/mafft --auto seqs/stage3_tree_input.faa > aln.faa
# MAFFT 7.525、--auto選択はL-INS-i（元ログもL-INS-i）
# ギャップ率>50%列除去（自作処理）→ aln_trim.faa
tools/env-ortho25/bin/iqtree -s aln_trim.faa -m LG+F+G4 -B 1000 --prefix stage3_rerun
# IQ-TREE 3.1.4
```

結果（実測転記）:

- 分類群54（元・再実行とも）
- アラインメント長: 元1,072aa、再実行1,042aaで**不一致**。
  列除去後は元・再実行とも308aaだが、trim後配列も完全一致ではない。
  同一版・同一戦略（L-INS-i）でも一致しなかった原因は未確認
  （スレッド並列の非決定性等が考えられるが断定しない）。
  なお入力中の内部終止 `*` 2件（Sarg2OGlocus09、15）は元・再実行とも
  MAFFT出力で除去されていた。
- 候補5配列（CAND_OG0012280）を他49分類群から分けるスプリットは
  元・再実行とも存在し、UFBootは元80、再実行**88**。
  結論（候補単系統性の維持、Sargassum座位は候補クレード外）は不変。
- 再実行成果物: `stage3_rerun_2026-12-13_aln_trim.faa`、
  `stage3_rerun_2026-12-13.treefile`。

## 追跡可能性確認で代替した部分（ゲノム直接検索等）

元ファイルの実測照合（2026-12-13）:

- `results/miniprot_sargassum_genome.log` に実行コマンド原文が残る:
  `tools/env-miniprot/bin/miniprot -t 2 --outs=0.5 --outc=0.05 -p 0.5 --trans
  audit_response/scratch/sarg/ncbi_dataset/data/GCA_062053382.1/GCA_062053382.1_ASM62053382v1_genomic.fna
  audit_response/stage3_sargassum/seqs/miniprot_queries.faa`
  （Version: 0.18-r281、507,207,597 bases in 34 contigs、mapped 16 sequences）
- `results/miniprot_sargassum_genome.paf`: PAFレコード54件。
  クエリはSargassum自種2OG 10配列のみで、OG0012280クエリ6配列のヒットは0件
  （元reportと一致）。
- `results/sargassum_2og_genomic_loci.csv`: 25座位、`n_hits`合計54でPAFと一致。
  `seqs/sargassum_2og_genomic_loci.faa` も25本。
- 低閾値 `results/miniprot_OG0012280_sargassum_lowthresh.paf`:
  1レコードのみ（OG0012280|Saccharina_japonica__11146、12aa断片、
  CM204184.1:10995466-10995502。元reportと一致）。
- `seqs/miniprot_queries.faa`: 16本（OG0012280褐藻5＋Sargassum HMM 2OG 10＋
  Schizocladia CAM9596989.1）。
- DIAMOND距離確認（最良48.9bit・同一性25.7%・214aa・e=6.05e-10）は
  実行コマンド・出力ファイルが残っておらず、追跡可能性はreport記載のみ。
  再構成不能部分として明記する（stage3_reconstruction.md参照）。
- 座位クラスタ化基準、触媒残基抽出、作図の実装も記録なし（同上）。

### 入力・出力チェックサム（SHA256、2026-12-13実測）

作業ディレクトリ `carotenoid-brown-fucoxanthin/` からの相対パス。

```
31773592ae7dcf237a9e33f2bc6ccbac432eae49fdc4a702d463fb16571cccc2  orthogroups/input_fasta/Sargassum_hemiphyllum.faa
753bc53bc974249e3aa7349840a6e203833fc0e0bcab245ca72cb7fee866f91b  audit_response/stage3_sargassum/seqs/miniprot_queries.faa
1d1d72d98d396116e1ecd32d5e485f070438094c78ec942c7300095072290982  audit_response/stage3_sargassum/seqs/sargassum_2og_proteome.faa
d4fee347778622d7b1385daa44b0fdf2576eb790c12f92dea72ba09b20d542b7  audit_response/stage3_sargassum/seqs/sargassum_2og_genomic_loci.faa
561a5451360cc87c0e0394d8d56990780c10fa5ba559f6ccc5dadcda3404e9c4  audit_response/stage3_sargassum/seqs/stage3_tree_input.faa
af5451046f70e9496f46eb56d7c7c899b8888b5ecf7c76bccdc6cef616121b89  audit_response/stage3_sargassum/seqs/stage3_aln.faa
a5a380a5a5fab6fc1ceeaa7e838488f95e59b73349ceb449034c56a263402d51  audit_response/stage3_sargassum/seqs/stage3_aln_trim.faa
d504f7acd710114817f2411e71b28a26e8a07fc23bf5ee399091e95132b7e2c3  audit_response/stage3_sargassum/results/hmmsearch_sargassum_proteome.out
1f823930fb5d7387af787f665d8333173fe8d5e7526ffd122c4ca19e1d7ae916  audit_response/stage3_sargassum/results/hmmsearch_sargassum_proteome.domtbl
1c42a245776ba66ce853df5450f32f9d1b557276308271bd34a94e8b74704b4c  audit_response/stage3_sargassum/results/miniprot_sargassum_genome.paf
fb9aa6498b09c06f71205d16a9f9aa95eb1c41293d53ef083853984073bb0cf9  audit_response/stage3_sargassum/results/miniprot_sargassum_genome.log
b24cb7ee44f7eff7f50d2e9a14662bf4c5b0501a0d4e08db081b7039d06f1b39  audit_response/stage3_sargassum/results/miniprot_OG0012280_sargassum_lowthresh.paf
6af6a2f827b2d908b7a12209b5ae6a8c3c223dda278af65b468e0821bf04161e  audit_response/stage3_sargassum/results/sargassum_2og_genomic_loci.csv
697e30b0f5055489307a2eec6f1b3e1b78175a0626baf11d4a04d52dd97afa64  audit_response/stage3_sargassum/results/catalytic_residues.csv
636125a798a490558533f4c89a6b4047cdcb6d1f734d2b20b9a3d6eee5c7eea0  audit_response/stage3_sargassum/results/stage3.treefile
94ffea530628d0ef4578d179859cfed9023240443c13ed251ec2dbc05efb0478  audit_response/stage3_sargassum/results/stage3.contree
45411d0d2f91b139649fb6ddfec0b66e8228336a15eb6c9a0501b207e0d3e742  audit_response/stage3_sargassum/results/stage3.log
5522572d12cbb214f35d519b579661b5f305af121bc3269ee662cf64e6355e1e  audit_response/stage3_sargassum/report.md
```

## 判定

stage3の結論（SargassumにOG0012280代替パラログは検出されず、
自種2OGは25座位回収できる検索系で候補クエリは標準閾値ヒット0）は、
HMM部分の完全一致再実行、系統樹部分の同一スプリット再現、
ゲノム検索部分の入力・出力・コマンド・チェックサム追跡により
再現可能性が担保されたと判断する。ただしゲノム直接検索自体の
完全再実行は未実施であり、原稿・Supplementではその旨を
「再実行」ではなく追跡可能性確認として区別して書くこと。
