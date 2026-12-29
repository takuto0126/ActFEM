# ActFEM リリースノート

ActFEM とマニュアルのバージョン履歴です。節番号はマニュアル（[ActFEM_manual_v1.5_ja.md](ActFEM_manual_v1.5_ja.md)、英語版：[ActFEM_manual_v1.5.md](ActFEM_manual_v1.5.md)）のものです。英語版：[RELEASE_NOTES.md](RELEASE_NOTES.md)。

## Version 1.5.2
2026年12月29日：制御ファイルを読み込むときに内容を確認し、誤りがあれば、わかりにくい実行時エラーではなくメッセージ（`GEGEGE`）を表示して停止するようにしました。順計算の制御ファイル（`readparam`、src/common/m_param.f90。メッシュ生成、順計算、インバージョンで使用）では、`# of observatory` が実際に書かれた観測点の数と一致しない場合（観測点の座標が読めない、または `ixyflg` が読めないか 0、1、2 以外）と、`# of sources` が読めないか1未満の場合に停止します（[7.1.1](ActFEM_manual_v1.5_ja.md#sec7_1_1) 参照）。インバージョンの制御ファイル（src/src_inv_joint/m_param_jointinv.f90）では、`# of srces for inv` が 1〜nsource でない場合、送信源番号が範囲外または重複している場合（送信源のブロックが足りない場合など）、`# of obesrvatories` が1未満の場合に、ebfem_inv_joint.exe が停止します。ACTIVE のデータファイルは `status="old"` で開くようにしました。ファイルがない場合はファイル名を表示して停止します（これまでは空のファイルが作られ、わかりにくい読み込みエラーで停止していました）。行数が周波数の数より少ないファイルも、ファイル名を表示して停止します。データファイル名に、観測点番号に対応する active.ctl の観測点名が含まれていない場合は警告を表示します（[7.3.1](ActFEM_manual_v1.5_ja.md#sec7_3_1) 参照）。新しい確認では `error stop` を使うので、rank 0 が停止すると mpiexec がすべてのプロセスを終了させます。Joint_test/ のインバージョンテストの run.sh（と Joint_test/fwd_3DMT_light/run.sh）では、標準エラーもログに書き込むようにしました（`2>&1 | tee`）（[4.5](ActFEM_manual_v1.5_ja.md#sec4_5) 参照）。

## Version 1.5.1
2026年11月30日：メッシュ生成で、各観測点と送信源の各細分化点の細分化の範囲（半径 3 × `sigma_obs` または 3 × `sigma_src`）が内側の領域（`west bound`〜`north bound`）に収まっているかを確認するようにしました。はみ出した点があると、3dgeo.exe、meshgen1.exe、meshgen2.exe は `!!! ERROR in mesh control file !!!` と、はみ出した点を表示して停止します。bound を広げるか、`sigma_obs` / `sigma_src` を小さくしてください（[7.1.2](ActFEM_manual_v1.5_ja.md#sec7_1_2)、[8.3](ActFEM_manual_v1.5_ja.md#sec8_3) 参照）。確認は新しいサブルーチン `checksigmainbound`（src/common/m_param.f90）で行います。これに合わせて、Fwd_test/mesh_flat/aso.ctl の `south bound` を -1.7 から -1.8 に、Fwd_test/mesh_flat/aso_rotate.ctl の bound を ±2.1 km に広げました。Fwd_test/ の順計算テストの前に、Fwd_test/mesh_flat/ のメッシュを作り直してください（meshgen.sh）。Joint_test/ のメッシュ（mesh_joint、mesh_light）は変わりません。マニュアルでは、メッシュのパラメータの模式図を加え（[7.1.2](ActFEM_manual_v1.5_ja.md#sec7_1_2)）、上記の条件を説明し、制御ファイルの例（[7.1.3](ActFEM_manual_v1.5_ja.md#sec7_1_3)）の bound をこの条件を満たす値に変え、バージョン履歴をマニュアルからこのファイルに移しました。

2026年11月30日：各ソースフォルダの `make clean`（src/*/Makefile*）で、そのフォルダだけでなく、`VPATH` に含まれるすべてのフォルダ（src/common/ など）の成果物（`*.o`、`*.mod`、`*.mod0`、`*.exe`）も削除するようにしました。これまでは共有フォルダに残ったオブジェクトファイルやモジュールファイルが他のフォルダのビルドで使われ、`Error in opening the compiled module file` などのエラーになることがありました。

## Version 1.5
2026年11月25日：マニュアルを大幅修正しました。メッシュ生成・順計算の制御ファイルの説明（[7.1](ActFEM_manual_v1.5_ja.md#Control_files)）を現在の形式に合わせて書き直し（項目、条件、各項目を使うプログラム、例）、水位制御ファイルの説明を追加しました。メッシュ生成チュートリアル（[8](ActFEM_manual_v1.5_ja.md#Mesh_generation_tutorial)）を、現在のメッシュフォルダ（Fwd_test/mesh_flat/、Joint_test/mesh_joint/、Joint_test/mesh_light/）に合わせて書き直し、比抵抗モデルの作成（[9](ActFEM_manual_v1.5_ja.md#Generation_of_resistivity_model)）を change_model2cond.exe による現在の手順に合わせて書き直しました。インバージョンコードを src/src_inv_joint/ に統合し、ソースフォルダ構成（[5](ActFEM_manual_v1.5_ja.md#Source_folder_tree)）を更新しました。すべての節・小節にアンカーを付け、本文中の節番号への参照をリンクにし、目次に小節を加えました。インバージョンの制御ファイルの説明（[7.3](ActFEM_manual_v1.5_ja.md#Inversion_control)）を加え、本文中のフラグ（`icombine` など）から説明の箇所へのリンクを付けました。

## Version 1.4
2026年11月23日：ACTIVE 順計算、メッシュ生成、同時インバージョン（ebfem_inv_joint.exe）で、折れ線（複数ダイポール）送信源が利用可能になりました。各送信源は、始点・終点（単一ダイポール、従来形式）または `File:` による送信源点ファイル（閉ループを含む、直列につながった複数ダイポール）で指定できます（[7.2](ActFEM_manual_v1.5_ja.md#Source_definition) 参照）。ループ送信源のテスト（Fwd_test/active_loop/）と、解析解との比較スクリプト（compana_loop.py）を追加しました（[3.5](ActFEM_manual_v1.5_ja.md#sec3_5) 参照）。

2026年5月30日：ACTIVE（CSEM）および MT インピーダンスとの同時インバージョンで、ティッパーインバージョンが利用可能になりました。

## Version 1.0
最終更新日は2021年9月30日。順計算とインバージョンが利用可能です。
