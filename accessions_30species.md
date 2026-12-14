# アクセッション一覧（30種、最終版 2026-12-13）

本体は `accessions_30species.csv`（30行）。土台は
`audit_response2/stage6_reproducibility/accessions_30species.csv`（2026-12-12整備、
アセンブリ欠け0種）で、本版では最終順位に合わせて判定列を追加した。

- 分母: B17 17種＋D案追加8種＋独立複製5種＝30種
- 判定列: OG0010211（第一候補）、OG0012461（第二候補、
  `competitor_phylogeny/og0012461/results/distribution30.csv` のRECON_verdict転記:
  present 6／weak_undetectable 2／absent 22）、OG0012280（第三／Supplement）、
  OG0010111（除外競合、`competitor_phylogeny/og0010111/results/distribution_30species.csv`
  のverdict転記: present 18／absent 12）
- OG0012791（除外競合）は30種分布を実施しておらず、S. sculperaゲノム検索のみ
  （`audit_response2/stage4_og0012791/report.md`）。CSVでは
  `not_assessed_30species` と明記し、判定を推測で埋めていない。
- present = identity≥0.30かつcoverage≥0.50、weak_undetectable =
  coverage≥0.20かつidentity≥0.25（present未満）、absent = それ未満／ヒットなし
  （miniprotゲノム直接検索。B17種の一部はOrthoFinder割当が根拠で、
  `distribution_evidence` 列に明記）
- 候補タンパク質アクセッションは注釈のある種のみ（E. siliculosus
  CBN74164.1／CBJ31178.1、Schizocladia CAN0418357.1／CAM9596989.1、
  OG0012461はCAM9935580.1、除外競合はCAM9902727.1／CAM9261603.1）。
  他はMetaEuk予測／miniprot再構築モデルでアクセッションなし（欠けとして明記）。
  OG0010211拡張408aaモデル（下限）にもアクセッションはない。
- ゲノムFASTAは検索後削除済みの種が多い。再現は本表のアセンブリ
  アクセッションからNCBI Datasetsで再取得することが前提。

## 2026-12-14 修正

OG0010211判定列が旧クエリ基準（present 7／weak 1／absent 22）のまま
原稿・Table 3（7／5／18）と6種不一致だったため修正した
（weakへ: Phaeothamnion、Phaeosaccion、Prymnesium、Rebecca、
Pelagomonas calceolata。absentへ: Skeletonema costatum）。
判定はbest-hit規則（coverage×identity最大の単一ヒット）に依存し、
any-query読みではRebecca billardiaeがpresent到達（id 0.3047）で
present 8になる。詳細は `verification_notes_2026-12-14.md`。
原稿本文の数値に変更はない。
