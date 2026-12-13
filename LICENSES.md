# ライセンス分離文書（案、2026-12-13作成）

本パッケージは権利の由来が異なる3層からなる。**一括して単一ライセンスを
主張しない。** Zenodo等への実アップロード時に著者が最終確定すること。
本書はその確定のための案であり、法的助言ではない。

## 1. 自作スクリプト — MIT License（案）

対象: `scripts/` 以下の自作 Python/Shell スクリプト（110件）および
`stage3/stage3_reconstructed_commands.sh`。
著作権者表記・年は公開時に著者が記入する（本案では空欄）。

> MIT License
>
> Copyright (c) [year] [author]
>
> Permission is hereby granted, free of charge, to any person obtaining a copy
> of this software and associated documentation files (the "Software"), to deal
> in the Software without restriction, including without limitation the rights
> to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
> copies of the Software, and to permit persons to whom the Software is
> furnished to do so, subject to the following conditions:
>
> The above copyright notice and this permission notice shall be included in
> all copies or substantial portions of the Software.
>
> THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
> IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
> FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
> AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
> LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
> OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN
> THE SOFTWARE.

注意: スクリプトが呼び出す外部ツール（MetaEuk、MMseqs2、DIAMOND、
OrthoFinder、MAFFT、IQ-TREE、HMMER、miniprot等）は各ツールの
ライセンスに従う。本案はそれらを再配布しない。

## 2. 解析結果（自作の集計・判定・マトリクス）— CC BY 4.0（案）

対象: `data/` の全OGマトリクス（27,514 OG × 17種のカウント／在不在／
メンバー一覧の集計結果）、`accessions_30species.csv` の判定列、
`script_input_output_map.csv`、`versions.md`、本README等の文書、
系統樹ファイル（`.treefile`）等の解析出力。
Creative Commons Attribution 4.0 International (CC BY 4.0) を案とする。
帰属表示は著者名・論文／パッケージ名・DOI（発行後）を記すこと。

## 3. 公開データ由来の配列 — 元データの条件に従う（本パッケージは権利を主張しない）

対象: `sequences/` 以下のアミノ酸配列。内訳は由来により異なる。

- **注釈タンパク質の複写**: 例 CAN0418357.1、CAM9596989.1、
  CAM9935580.1、CAM9902727.1、CAM9261603.1（Schizocladia注釈）、
  CBN74164.1／CBJ31178.1 に対応する Ectocarpus 注釈由来配列、
  系統樹入力中の UniProt 参照配列等。これらは公開データベース
  （NCBI／ENA／UniProt等）由来であり、再利用は各データベースおよび
  原提出者の条件・引用要件に従う。CC BY 4.0 の対象に含めない。
- **自作モデル配列**: MetaEuk予測／miniprot座位再構築により公開ゲノム
  （accessions_30species.csv のアセンブリ）から導出した配列
  （例 OG0010211 褐藻6種の364–408aa下限モデル）。導出作業自体は
  著者の解析結果だが、元ゲノム配列の権利・条件は原データに帰属する。
  再利用時はアセンブリのアクセッションと原論文を引用すること。
- **Pfam HMMモデル**: 本パッケージには含めていない（InterPro／Pfamから
  再取得する。PfamはCC0で配布されているが、取得時点の条件を確認すること）。

配列ファイルのヘッダに出典（source=）を明記したのはこの分離のためである。
再配布可否に疑いがある配列は、アクセッションと座位座標からの再取得で
代替できるよう `sequences/sequence_index.csv` と
`accessions_30species.csv` に座標・アクセッションを残した。

## 4. 補足事項

- 著作権者名・年（LICENSE: Copyright (c) 2026 Yuki Fukaya）とZenodoメタデータ
  （creator、license欄 CC BY 4.0）は確定済み。データセットDOI
  10.5281/zenodo.25155856、プレプリントDOI 10.5281/zenodo.25156000。
- 入力プロテオーム17種FASTA／all_proteins.faa（218,737本）は容量と
  再配布条件の判断が未了のため本パッケージに含めていない（README参照）。
