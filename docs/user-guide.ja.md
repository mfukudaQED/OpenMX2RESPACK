# OpenMX2RESPACK 利用ガイド

通常実行用のOpenMX → RESPACK変換コード。SCF/CWFから波動関数・固有値・Wannier情報を変換し、RESPACKの入力を生成する。OpenMX、RESPACKそのものは別途用意する。cRPA計算はこの変換コードの実行範囲外。

**対応ソース：2026-12-02 S8。** Job3235273でLAPACK/ELPA2両版ビルド成功、La2CuO4通常変換成功。SrVO3/GaAsはS1〜S5で通常変換成功。3物質の公式静的cRPA/W/JはJob3235609で正常終了。正式Gateとは区別する。本ソース配布用スナップショット自体は再ビルドしていない。権利条件はdistribution-status.ja.mdを参照。

## 1. ビルド

必要環境：Linux x86-64、C11、MPI、OpenMP、LP64のoneMKL/LAPACKE、実行時のspglib C共有ライブラリ。通常版のSHA-256・OpenSSL/libcrypto直接依存は§20.4で撤廃済み。ELPA2版のみIntel Fortranと対応ELPAオブジェクトが追加で必要。

一般Linux環境で互換MPI・oneMKL環境を有効化し、ソースディレクトリで実行する。詳細は[導入ガイド](install.md)。

```bash
: "${MKLROOT:?Set MKLROOT to your oneMKL installation}"
make -j4 MPICC=mpicc
```

通常版だけの独立ソースではMakefileが既定。生成される `omx2respack` はLAPACK ZHEGVD版。初回ビルド以降は依存ファイルの変更をmakeが判断する。コンパイラ、ライブラリやABIを切り替える際は `make production-clean` で通常ビルド生成物のみ消去して再ビルドする（入力・出力は消去しない）。

| 変数 | 用途 |
|---|---|
| MKLROOT | LP64 oneMKLのルート |
| MPICC | LAPACK版MPI C wrapper（既定mpicc） |
| PROD_CFLAGS / PROD_OMPFLAGS | Cフラグ / OpenMPフラグ |
| PROD_LAPACK_CPPFLAGS / PROD_LAPACK_LIBS | LAPACKEヘッダー / リンクオプション |
| PROD_LDLIBS | libm, libdl等（libcrypto不要） |
| ELPA2_MPICC / ELPA2_MPIFC | ELPA2用MPI C/Fortran wrapper |
| ELPA2_CFLAGS / ELPA2_FFLAGS / ELPA2_OMPFLAGS | ELPA2側フラグ |
| ELPA2_DIR / ELPA2_OBJECTS | ELPA2オブジェクト置場 / 明示リスト（後者優先） |
| ELPA2_LIBS | ELPA2リンク用数値ライブラリ |

既定LAPACK版はMKL sequential＋GCC OpenMP、ELPA2版はMKL threaded＋Intel OpenMPを使用する。同一ELF内でMPIやOpenMPの実装を混在させない。異なる環境でのビルドは依存関係に合わせて変数を設定する。

### ELPA2版

OpenMX 4.0.1のELPA 2018.05.001系ソースを、同一Intel MPI/Intel Fortran/Intel OpenMP/LP64 MKLでビルドした互換オブジェクトを用意する。既存のOpenMXビルドシステムのELPAコンパイル手順を利用し、OpenMX本体のmainをリンクしない。以下22個が今回実際にリンクしたオブジェクト集合。別のELPAバージョンのABI互換性は保証しない。

```text
elpa1.o
solve_evp_real.o
solve_evp_complex.o
mod_precision.o
elpa_utilities.o
elpa1_compute_real.o
elpa1_compute_complex.o
aligned_mem.o
elpa2_determine_workload.o
mod_redist_band_real.o
mod_redist_band_complex.o
mod_pack_unpack_cpu_real.o
mod_pack_unpack_cpu_complex.o
real.o
complex.o
mod_single_hh_trafo_real.o
mod_compute_hh_trafo_real.o
mod_compute_hh_trafo_complex.o
elpa2_compute_real.o
elpa2_compute_complex.o
elpa_solve_evp_real_2stage_double_impl.o
elpa_solve_evp_complex_2stage_double_impl.o
```

同一ディレクトリにある場合：

```bash
make -j4 production-elpa2 ELPA2_DIR=/path/to/elpa_objects
```

異なる場所にある場合は `ELPA2_OBJECTS="..."` に全オブジェクトのパスまたは互換静的アーカイブを指定する。生成された `omx2respack-elpa2` とJSONの `ks_solver: "elpa2"` を組み合わせる。ELPA2オブジェクトはこのソース候補に同梱しない。

## 2. OpenMXで入力を生成

現在の通常入口は、非磁性・SOCなし・scalar SCFOUT v3、非シフト一様kメッシュ、AOガイド、空間対称性＋時間反転（既定）、時間反転のみ、またはcovariantが対象。OpenMXの入力では、少なくとも次の設定が必要（構造、PAO、SCF条件、ガイドとエネルギーwindowは対象物質に合わせる）。

```text
level.of.stdout          1
level.of.fileout         1
scf.SpinPolarization     off
scf.SpinOrbit.Coupling    off
HS.fileout               on
CWF.Calc                 on
CWF.Guiding.Orbitals     AO
CWF.window.function      Poly
CWF.Wannier90.fileout    on
CWF.fileout.flag         off
```

標準AOの `CWF.Guiding.AOs` ブロックに各元素種の全radial shellを順番に列挙し、対象とするshellを1、対象外を0にする。shellを選択するとその全角成分が対象となる。例えばGa/Asのs1・p1を選択する8 CWFのガイドブロックは、各元素の基底がs3p2d2f1であれば以下の形になる。これは構文例であり、当該物質の通常変換成功を保証する入力ではない。

```text
<CWF.Guiding.AOs
 Ga  1s 1 2s 0 3s 0 1p 1 2p 0 1d 0 2d 0 1f 0
 As  1s 1 2s 0 3s 0 1p 1 2p 0 1d 0 2d 0 1f 0
CWF.Guiding.AOs>
```

同じOpenMX実行で得られる以下を保存する。stdoutはOpenMXの通常の起動コマンドでリダイレクトして保存する（例：`mpiexec -n 4 openmx material.dat -nt 2 > openmx.stdout 2> openmx.stderr`（OMP_NUM_THREADS=2の設定例）、実際のMPI起動と割当は環境に従う）。

| ファイル | 内容 |
|---|---|
| material.dat | 元のOpenMX入力 |
| material.out | 収束・化学ポテンシャル・k点等 |
| material.scfout | SCFのH/S等 |
| material_0.amn | CWF射影 |
| material_0.eig | エネルギー |
| material_0.win | 格子・k点等 |
| openmx.stdout | 元のCWF window出力 |
| material_0.mmn | Berry中心を選択した場合に必要 |
| DFT_DATA/PAO | 実際の計算に使用したPAO |

SCFOUT、入力、out、AMN/EIG/WINと、使う場合はstdout/MMNを同じ計算ディレクトリに置く。別実行のデータを混ぜない。標準AOではstdout（省略時out）内の実際の `MinN= ... MaxN= ... (MaxN-MinN+1)= ... TNum_CWFs= ...` 記録を使う。記録を捏造しない。HO/MO、磁性・spinor、非一様・シフトメッシュは対象外。

### 明示物理metadata（特殊ガイド）

標準AOでは省略する。実験的T2G等で必要な場合は、同じproducerが生成した真正な `input.source_index` と `input.cwf_metadata` の両方を指定する。片方だけでは実行できない。

- source_index：p1g2-source-index-v1 TSV。source_band_min1/source_band_max1、n_ao、n_cwf、atom行（原子番号は1始まり、AO/CWF startは0始まり、count）を保持する。
- cwf_metadata：schema_version 1 JSON。n_source_ks_band、amn_band_start、n_amn_band、n_cwf、n_k、全順序付きwindows（k_index/band_start/n_window_band、start/indexは0始まり）を保持する。

SrVO₃成功例は特別なT2G対応producerと上記metadataを使用した。T2G拡張OpenMXや専用metadata生成器の配布は本候補に含めない。未対応の標準OpenMXにT2G設定を加えるだけでは再現できない。

## 3. 変換設定

`examples/converter.json` を計算作業ディレクトリにコピーして編集する。相対パスはJSONの位置ではなく起動時の作業ディレクトリ基準。

| 項目 | 意味 |
|---|---|
| input.openmx_input / openmx_output / scfout | OpenMXの実ファイル |
| input.pao_directory | 実際に用いたPAOディレクトリ |
| input.cwf_amn / cwf_eig / cwf_win | 同一runのWannier90出力 |
| input.openmx_stdout | 標準AOのwindow記録がoutにない場合に指定 |
| input.cwf_mmn | Berry中心使用時のみ必須 |
| input.ao_linear_guides | covariant Berryで任意実係数ガイドを使う場合のみ（実材料未確認） |
| input.source_index / cwf_metadata | 明示物理metadata（必要時のみ両方） |
| wavefunctions.pw_cutoff_ry | 波動関数のPW cutoff（Ry、SCFの密度cutoffとは別） |
| wavefunctions.ks_solver | lapack または elpa2 |
| wavefunctions.center_definition | guide_site_reference または berry_mmn_polar |
| symmetry.mode | auto（省略時の既定、空間対称性＋時間反転）、time_reversal_only（時間反転のみ）、covariant（電子状態保存閉部分群） |
| symmetry.spglib_library | spglib C共有ライブラリの実ファイルへのパス |
| symmetry.symprec_bohr | 対称性許容差、既定1e-5 Bohr |
| symmetry.time_reversal | true（既定、現行通常版ではfalse不可） |
| parallel.tile_rows | PW Gタイル行数、既定17 |
| parallel.memory_limit_mib_per_rank | rankごとの作業予算、既定512 MiB。全RSS上限ではない |
| output.directory | まだ存在しない出力ディレクトリ（親は作成済み） |

spglibは `spg_get_symmetry`、`spg_get_multiplicity` と3種のversion関数をexportする互換Cライブラリを指定する。今回使用したspglibは1.16.0。通常は独立したlibsymspg.soを推奨する。Python拡張を用いた特殊な過去の環境は[専用SKILL](../skills/openmx2respack-ohtaka/SKILL.md)を参照。Pythonは変換コードの通常依存ではなく、互換性のある独立Cライブラリなら不要。

### 通常実行の数値判定と開発検証

設計§20.2に従い、通常ELPA2は作業H/SをHermitian化し、通常ELPA2・ZHEGVD・KS/CWF接続では設計の作用素ノルム基準（既存の保守上界、許容差1e-7）を用いる。raw H/SのHermiticity、raw S Gramの各1e-8、S正定値、CWF rank・直交性、window/EIG整合、Berry/MMNと対称輸送を維持する。元SCFOUTは変更しない。AMN群別Gram・参照H_CWF比較は開発検証ビルドで従来どおり実施し、正式Gateは維持する。通常の異常終了時はnative k・段階・得られた判定値を表示する。通常完了は独立物理受入とは異なる。修正版99c586dのLa₂CuO₄通常実行はJob3231814で成功した。正常時の詳細残差最大値は未取得。

### 対称性モードの選択

`auto`（既定）は空間対称性を利用して直接計算するk点数を減らす。空間対称輸送の成立条件を満たさない場合は異常終了する。`time_reversal_only` は元OpenMXの全native kを直接計算し、恒等操作と時間反転だけでfull meshを構成する。`dat.symmetry` に恒等操作のみを出力する。標準AO/Poly・`berry_mmn_polar`・元MMNが必要で、spglibは恒等操作抽出に引き続き使用する。既存のKS/CWF・使用操作の輸送基準は変更しない。自動fallbackは行わない。例えばGaAsの5³ meshでは10点から63点へ直接計算点数が増える。GaAsの通常版TR-only変換はJob3231760で成功済み（63 native k、125 full k、80 Ry、32 MPI × 4 OpenMP、変換13秒）。autoの失敗履歴は維持する。

既存の `symmetry` オブジェクト内で `"mode": "time_reversal_only"` を指定する。`time_reversal` はtrueのまま、`spglib_library` は省略しない。その他の設定は `examples/converter.berry.json` と同じ。

### Wannier中心の選択

- guide_site_reference：ガイド原子位置と対称性の整合性を利用する。サイト占有・パリティ・stabilizer条件を満たす場合に限る。今回のSrVO₃はVサイトのt2gが対象。
- berry_mmn_polar：標準AO/Poly用。元のMMNを指定する（`examples/converter.berry.json`）。AMNのthin polar因子からMMN linkを射影し、完全な有限差分stencilを使ってBerry位相中心をCartesian Bohrで評価する。原子位置へのsnapや格子ベクトルshiftは行わない。元のcolumn-major MMNで最初のk点の隣接stencilが先頭に揃っていることが必要。Fermi/T2Gは未対応。GaAsとLa₂CuO₄で時間反転のみの通常実行に成功したが、一般物質への適用性・独立数値受入は未確認。欠損・不整合・特異link・使用する対称輸送の不整合時は失敗させる。サイト中心への自動fallbackはしない。

## 4. 実行

一般MPI環境の例（4 MPI×2 OMP、未実測の移植用配置）。対象のMPI launcherと実際のCPU/メモリ資源に合わせる。入力JSONのsolverとELFを一致させる。

```bash
export OMP_NUM_THREADS=2 MKL_NUM_THREADS=1
export OMP_PLACES=cores OMP_PROC_BIND=close OMP_DYNAMIC=FALSE
export TMPDIR="$PWD"
mpiexec -n 4 /path/to/omx2respack converter.covariant.json
```

標準AO材料ではexamples/GaAsまたはexamples/La2CuO4のconverter.covariant.jsonを使用し、LAPACK版ではks_solverをlapackへ変更する。JSONは同一runのデータを参照する。変換コードとJSONだけで実行でき、開発検証器や外部SHA引数は不要。Slurmの一般テンプレートはexamples/run.sbatch、ISSP ohtaka固有の設定は[専用SKILL](../skills/openmx2respack-ohtaka/SKILL.md)を参照する。

## 5. RESPACKへ接続

```text
respack/
  dir-wfn/
    dat.bandcalc    dat.eigenvalue  dat.kg
    dat.lattice     dat.nkm         dat.sample-k
    dat.symmetry    dat.wfn
  dir-wan/
    dat.ns-nb       dat.umat
    dat.wan         dat.wan-center
  COMPLETE
```

終了コード0とCOMPLETEを確認し、生成されたdir-wfnとdir-wanをRESPACKの計算ディレクトリに配置する。既存出力は上書きしない。承認済みの通常出力仕様として、新規出力先に直接書く。中断・異常終了で未完成のファイルが残る場合がある。終了コード0とCOMPLETEの両方を確認できない出力は利用しない。別名の新規ディレクトリで再実行する。COMPLETEは変換の構造的完了を示すもので、科学的精度の独立保証ではない。

RESPACKへの具体的な実行コマンド（静的cRPA・W3D・J3D）は[計算例](../examples/README.md)を参照。MPI数がMPI_num_qcommで割り切れる構成とし、計算条件は保持する。

## 6. よくある問題

| 症状 | 対応 |
|---|---|
| MKLやMPIが見つからない | 同じ互換コンパイラ・MPI環境でビルド・実行、MKLROOTとwrapperを確認 |
| ELPA2の未解決シンボル | オブジェクトの完全性、MPI/Fortran/OpenMP ABI、リンク順序を確認 |
| spglibロード失敗 | 共有ライブラリの実パスとldd依存を確認 |
| window/guideのエラー | 元のstdout、同一runのAMN/EIG/WIN、ガイド定義を確認 |
| 出力先エラー | 存在しないディレクトリを指定。親の書込権限・容量を確認 |
| 対称性・残差条件の失敗 | 不整合原因を確認。許容値を無断緩和したり中心定義をすり替えたりしない |

## 7. 実績と未完了事項

SrVO₃（13³、70 KS、3 CWF、80 Ry）の通常LAPACK/ELPA2両版をohtakaで8MPI×4OMP実行し、各34秒・23秒でnative12を生成した。既存参照との全固有値最大差は2.77e-7 eV未満、代表WFN/WAN/UMATは既存比較基準内。通常変換の大容量全係数独立比較と独立Reader検査は未実施だが、ELPA2通常出力を用いた公式静的全84q/86誘電行列・W3D/J3DがJob3232113で成功した（F4cpu 4ノード、80分29秒）。旧同一SCF独立参照に対して全86誘電行列最大差3.23924e-5、最大相対Frobenius差6.25633e-5、全RのW/J最大差2.29186e-6 eV、J非対角最大差1.01508e-7 eV。q052/q079は空間操作に対応するG添字置換を適用した。今回比較した既存数値基準内。詳細な数値比較は開発側保存報告に記録。SrVO₃入力例は `examples/SrVO3_static_crpa.in` と `examples/SrVO3_static_wj.in`（実績：128 MPI×4 OMP、4 qcomm、W/J各1 MPI×128 OMP同時実行、実効OMP数は未測定）。3物質の通常全経路が成立したが、最新版単一ELFの全物質実行・正式受入とは区別する。独立ソース候補c7a231aからの通常LAPACK/ELPA2ビルドはJob3232522で成功（i8cpu 1ノード、make -j4、oneAPI 2023.0.0、61秒）。両ELFの共有ライブラリ依存と--helpを確認済み。ELPA2は互換性のある既存22外部オブジェクトを使用。ohtakaで保存済みの実行ファイルは開発側の非公開成果物であり、この候補に同梱しない。同一module環境で使用し、spglib共有ライブラリはJSONで指定する。今回のビルドでは新たな物理計算を行っていない。GaAs（標準AO/Poly、5³、52 KS、8 CWF、80 Ry）では、外部metadataなしの自動経路とMMN Berry中心を使用したtime_reversal_only通常ELPA2版がJob3231760で成功した。全63 native k・125 full k・native12・COMPLETEを確認済み。通常変換は13秒（32 MPI × 4 OpenMP）。La₂CuO₄（標準AO/Poly、5³、130 KS、5 CWF、81 Ry）の修正版99c586d通常ELPA2変換はJob3231814で成功（63 native/125 full、32 MPI × 4 OpenMP、21秒、native12/COMPLETE）。La₂CuO₄の通常変換出力を公式RESPACKで使用し、静的全63q/65行列（Job3231824）とW3D/J3D（Job3231898）に成功した。旧同一入力診断版との全誘電行列最大差7.29122e-9、全RのW/J最大差4.40114e-9 eV、オンサイト名目C4最大差3.38104e-8 eV。全5×5複素行列は開発側保存報告に記録。独立物理受入とは区別する。GaAs通常出力も静的全63q/65行列（Job3231944）とW3D/J3D（Job3232020）に成功した。旧空間対称性利用版との全RのW最大差2.75442e-3 eV、相対Frobenius差3.51571e-4、J最大差2.72919e-3 eV、オンサイト名目p軌道対称性最大差1.49112e-3 eV。空間対称性以外の変換経路差も含む。全8×8複素行列は開発側保存報告に記録。通常変換のソース版はSrVO₃=5ccc93c、GaAs=f7aafa3、La₂CuO₄=99c586dであり、最新版単一ELFの全物質実行ではない。正式Gateは変更していない。通常出力の厳密atomic公開は必須条件から撤廃済み。La₂CuO₄のcRPA接続例は `examples/La2CuO4_static_crpa.in`。終了コード0とCOMPLETEを確認した新規変換のdir-wfn/dir-wanを新しい計算ディレクトリへコピーし、公式calc_chiqwを入力namelistで実行する。旧診断の誘電行列は混用しない。今回の例は静的全63q、Ecut_for_eps=3 Ry、130 KS、eta=0.1 eV。正常終了したdir-epsと同じ変換由来のdir-wfn/dir-wanを新しいW3D/J3Dディレクトリに置き、dir-modelを作成して公式calc_w3d/calc_j3dを実行する（`examples/La2CuO4_static_wj.in`）。GaAsの通常版静的cRPA例は `examples/GaAs8_static_crpa.in`（52 KS、8 CWF、epsilon cutoff 10 Ry、eta=0.1 eV、全63q、旧物理条件を維持）。W/J接続は `examples/GaAs8_static_wj.in` を参照（W全125R、JはR=0）。既存の正常終了した変換と静的誘電行列を使用し、再変換・cRPA再計算は不要。金属のΓ点intraband処理は公式RESPACKの既存制約に従う。投入は別承認。公開前に第三者コードとproducerの配布条件およびライセンスを確定する必要がある。

## 8. SrVO₃の公式RESPACK接続例

`examples/SrVO3_static_crpa.in` と `examples/SrVO3_static_wj.in` を収録。13³、70 KS、3 CWF、10 Ry誘電行列、静的全84q。MPI_num_qcomm=4は128 MPI（32 rank×4 q communicator）用の例。実際の割当に合わせる。Wは全2197 R、JはR=0。正常変換のdir-wfn/dir-wanを新規計算場所へ置き公式calc_chiqwを実行し、成功したdir-epsと同じ変換出力をW3D/J3Dの別作業場所へ配置し、dir-modelを作成して各公式実行体を実行する。Job3232113で成立済み。配布条件は [配布状況](distribution-status.ja.md) を参照。

## 標準OpenMXによる実入力例

[GaAs・La₂CuO₄の実行手順](../examples/README.md) を参照。公式OpenMX 4.0 + patch4.0.1（独自本体改変なし）による既存計算のSCF/CWF・変換・静的cRPA・W/J入力を収録した。インストール固有パスのみ置換。SrVO₃用namelistは参考として保持するが、特殊T2G producerとmetadata生成器は本候補に含まない。従来C0〜C8の独立科学検証は別管理。

## §20.4 OpenSSL非依存版の実績（2026-11-30）

ソースb70ff64、Job3232705のLAPACK/ELPA2両版を利用したGaAs通常変換Job3232716は32 MPI × 4 OMPで9秒・8秒、全native12とCOMPLETEを出力した。旧同一入力ELPA2結果との全KS固有値最大差は1.61e-8 Ha、代表3 full-k点のCWF PW最大差は1.21e-10、全UMAT直交性残差は1.20e-14以下。Γ点の近接縮退群の部分空間比較では相対残差4.71e-8以下。独立科学検証や全PW回帰の代替ではない。通常版にはOpenSSL開発ヘッダー・libcryptoリンクは不要。開発検証版のSHAは保持する。本候補は実ビルド済み通常ソースを収録したsource-only候補であり、更新パッケージ自体の再ビルド・全物質再計算は未実施。独自実装のGPL-3.0-or-later表示は全通常ソース・ヘッダー・Makefileに付与済み。外部依存の条件は配布範囲の文書を参照。


## covariant モード（S8、2026-12-02）

既存の設定JSONにおいて symmetry の mode を covariant に明示変更する。

```json
{
  "symmetry": {
    "mode": "covariant",
    "time_reversal": true
  }
}
```

上記は設定差分の例であり、既存の他の必須項目は維持する。auto/time_reversal_only は従来どおり。covariant は元のSCFOUTを変更せず、採用した閉部分群でH/Sを平均した作業配列を生成し、既存solver、polar CWF、PW射影、全k復元、native writerへ接続する。元の化学ポテンシャル・SCF全エネルギーのメタデータは維持する。対称性を物理的に課してよい系のみ選択すること。

初期実装は非磁性scalar、SOCなし、非シフト一様mesh、s/p/d/f、AO/Poly guide、全KSを対象とする。参照原子を保存し、meshと実guide空間に適合する閉部分群を選ぶ。guide_site_reference を利用できる物理条件は従来と同じ。Berry中心の必要な系で単に中心定義を置換してはいけない。既存EIG/窓・中心・PW/G・輸送の整合性条件は維持し、失敗時の自動fallbackは行わない。

### S5：新CWFのBerry中心

既存の converter.berry.json において symmetry.mode を covariant に変更する。wavefunctions.center_definition は berry_mmn_polar のまま、input.cwf_mmn を指定する。旧MMNの数値重なりは使用せず、隣接kと整数逆格子シフトだけを読む。新しく生成した dir-wan/dat.wan のfull-k CWF係数を使って対角Berry linkを計算し、既存有限差分stencilと位相からCartesian Bohr単位の dat.wan-center を得る。代表k点自体のpolar CWFのlittle group共変性（TR含む）、中心の対称変換とguideの整数セル位相を確認してから出力する。旧auto/time_reversal_onlyのMMN経路は不変。新しいBerry経路では非零fractional translationを含む操作を除外する（整数並進は零代表へ正規化）。非共型群全般、原点非固定操作、中心が単純な対称軌道を構成しないケースは未対応または条件不成立となる。

### S5：汎用AO線形結合ガイド

入力JSONの input に "ao_linear_guides": "ao-linear-guides.txt" を追加できる。標準AO/Polyの元exportと同じCWF数・バンド窓を使用し、auto metadata経路で covariant + berry_mmn_polar に限定する。元AMNは次元・入力互換性のために読むが、新しいガイドの参照係数にはしない。旧source_index/cwf_metadata、特殊T2G入力との混用不可。ファイルの3列は CWF番号(1始まり)、OpenMX native AO番号(1始まり)、有限非零実係数。#コメント・空行可。各列は係数のEuclideanノルムで正規化し、重複項・線形従属列を拒否する。AO番号は元入力の原子順、l、radial、OpenMX実調和関数成分順で数える。下記は4 AOから2 CWFを作る例（実材料の物理入力ではない）。

```text
# CWF AO coefficient
1 1 1.0
1 2 1.0
2 3 1.0
2 4 -1.0
```

examples/converter.covariant-berry.json と examples/ao-linear-guides.txt を参照する。標準AO guideを使うなら ao_linear_guides 行を削除する。自由な実係数の組合せを指定できるが、空間対称性はそのguide部分空間・整数セル移動を保存する閉部分群に限られる。複素ガイド・HO/MO・磁性/SOCは対象外。GaAs/La2CuO4の標準AO Berry経路は実材料成功済み。ただし任意AO線形結合ガイドの実材料は未確認。

追加のKS計算・PW射影をせず、生成済みのfull-k native CWFレコードをrootで読み直す。全k係数をメモリに常駐させず2レコード＋native readerの一時領域を予算内に確保する。現時点では対角linkのみを計算し、独立linkファイルを生成しない。有限PW cutoffの収束性、分枝の一般的整合性、rootのI/O性能は未評価。S8のビルド・La2CuO4変換と3物質の公式静的RESPACK接続は確認済み（末尾参照）。ソース実装の追加であり正式Gateと既存計算結果は変更しない。

### S8：SCF実空間格子と電子状態に対応した対称性選択

設定は従来の symmetry.mode=covariant のまま。追加のユーザー設定は不要。実際の OpenMX .out（input.openmx_output）の Num.Grid1./Num.Grid2./Num.Grid3. から実空間積分格子寸法を読み、結晶・kメッシュ・guide・native出力の条件に加えて、格子の整数対応、保存済みEIGの等価k点間固有値差、元SCFOUTの操作別H/S残差で絞る。実格子寸法が不足・矛盾している場合は明示的に失敗する。SCF cutoffから格子寸法を推定しない。

操作候補の目安は EIG 1e-6 eV（既存EIG比較と同じ値）、H 1e-6 Ha、S 1e-8。これらは操作の選別用で、最終の既存EIG・CWF/中心・native出力の受入条件の変更ではない。残った操作が閉じないときは既存の決定的閉包選択で部分群を構成する（最大位数は保証しない）。空間操作が恒等のみとなることもある。time_reversal_only/auto は不変。零原点基準の格子条件は実格子の任意の原点ずれまでは保証しないので、H/SとEIGも用いる。元のSCFOUTやEIGは書き換えない。

Job3235245の保存データではLa2CuO4に対する8操作中、36x36x28格子を保存する2操作のみがHも保存し、TR込み39既約k点の候補が得られた。SrVO3 40^3・48操作/84点、GaAs 32^3・24操作/10点の保存EIGは全採用操作で1e-6 eV以内。S8でLa2CuO4の2操作/39点が実際に成功した（Job3235273）。SrVO3/GaAsのS8実行は未確認。実空間変換の追加時間・MaxRSSも未測定。H/S候補選別は既存変換ルーチンを共用し、同じ一時配列を各候補に再利用する。選定後の群平均は従来どおり別途実施する。ログ COVARIANT_ELECTRONIC_GRID に候補数、格子/EIG/H/S選別後の操作数、閉部分群の操作数を出力する。


## 最新の実行結果

## Covariant update (2026-12-02)

| Material | source | old/new k/q | old/new conversion (s) | old/new static cRPA (s) | W max difference (eV) | W relative Frobenius |
|---|---|---|---|---|---:|---:|
| SrVO3 | ddc1cf6 |84/84|23/30|3205/5845|1.43209e-4|6.98842e-5|
| GaAs | ddc1cf6 |63/10|13/4|161/31|1.08382e-3|2.10781e-4|
| La2CuO4 | 239f1aa |63/39|21/13|2764/562|4.93844e-3|4.21495e-3|

| Material | J max difference (eV) | V max difference (eV) | X max difference (eV) | W/J time old→new (s) |
|---|---:|---:|---:|---|
| SrVO3 |1.43209e-4|7.90e-9|7.90e-9|1106→1121 / 1605→1618|
| GaAs |1.08382e-3|2.59e-8|1.99e-8|67→53 / 75→75|
| La2CuO4 |4.93793e-3|1.00e-10|0|75→60 / 1303→1262|

All 63,292 complex entries compared at identical R/orbital indices, no post hoc symmetrization. Static cRPA MaxRSS (KiB per maximum MPI task): SrVO3 625824→578440, GaAs 297232→201104, La2CuO4 773036→484648. MPI counts also changed 128→256, 30→120, 28→112 (4 threads/rank). SrVO3 slowed down by 82.4%; causes were not isolated. GaAs and La2CuO4 speedups combine symmetry and resources, not equal-resource scaling. W/J used 1 MPI ×128 OMP; Slurm issued CPU-per-task warnings but all six steps completed. The new three-material job completed 9/9 steps in 2:04:33 on 16 nodes. The comparisons are against previous ordinary runs, not formal fixed-reference acceptance; SrVO3 W and off-diagonal J differences exceed the numerical levels of the historical fixed-reference criteria. No gate changed.

Onsite equivalence (maximum complex spread): SrVO3 U 22.64→1.226 µeV, U′ 10.82→0.756 µeV, off-diagonal J 3.550→0.0675 µeV; GaAs Ga-p U 238.1→19.70 µeV, As-p U 1491.1→6.431 µeV; La2CuO4 dxz/dyz U 0.03381→3.821 µeV. The latter is a small absolute worsening. The S8 source was built in Job3235273 and physically used for La2CuO4; GaAs/SrVO3 have not been rerun with S8. Dynamic covariant screening is not tested.

3物質の旧成功設定と新covariant設定はexamplesを参照。SrVO3では128 MPI×4 OMPを出発点にする。新規出力に旧dir-epsを混用しない。既存の正式数値受入条件は変更していない。
