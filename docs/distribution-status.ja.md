# ライセンス・配布範囲・外部依存関係

OpenMX2RESPACKの独自実装はGPL-3.0-or-later、著作者はMasahiro Fukuda。LICENSEはGNU GPLv3全文、個別ソースのSPDX表示はGPL-3.0-or-later。2026-12-02の権利者確認・承認に基づいて、従来の156ファイル（Makefileを含む）に加え、OpenMXの形式・数値規約を参照する4ファイルとcovariantの2ファイルにも同じ表示を付与した。第三者の権利を取得・再許諾したという意味ではない。参照元とその著作者名はTHIRD_PARTY_NOTICES.mdに保持している。

| 対象 | 配布範囲・条件 |
|---|---|
| OpenMX2RESPACK | C/Fortran・ヘッダー・Makefile・文書・入力例・実行テンプレート。独自実装はGPL-3.0-or-later |
| OpenMX | 4.0 + patch4.0.1を使用した実績。公式ソース・実行体・PAO/VPSは同梱しない。実際の版の上流ライセンスに従う |
| RESPACK | 別プロセスとして実行する。公式ソース・実行体を同梱しない。実際の版の配布条件に従う |
| ELPA 2018.05.001 | オプション。互換オブジェクトは別途準備。対象上流ヘッダーのLGPLv3表示と実際の配布条件を尊重する |
| spglib | 外部C共有ライブラリ。実績版1.16.0のメタデータはBSD-3-Clause。実際の版の通知・条件に従う |
| Intel oneAPI/MKL/MPI・OpenMP | 利用者が互換環境を準備。ライブラリ・ランタイム・リンク済みELFは同梱しない |

通常版はOpenSSL/libcryptoに直接依存しない。特別なリンク例外は付与しない。外部依存を含むバイナリの再配布は本ソース配布の範囲外で、実際の依存関係に応じたライセンス確認が必要。

OpenMXの実調和関数・ファイル形式・数式などの参照と上流コードの転載・翻案は区別する。第三者通知は[THIRD_PARTY_NOTICES.md](../THIRD_PARTY_NOTICES.md)を参照する。特殊SrVO3 T2G producerとそのmetadataは同梱しない。標準GaAs/La2CuO4のAO/Poly入力例には不要。

科学的な適用範囲と実行実績は[利用ガイド](user-guide.ja.md)・[数値比較](benchmarks.md)を参照。通常実行成功と独立した厳密数値受入は区別する。一般環境での移植用例は未実測。GPLで付与された権利に追加制限を課さない。
