# SAP体積計算プロジェクト

## 研究の目的
- 北大 土壌保全学研究室の卒業研究。土の中での高吸水性ポリマー(SAP)の膨潤を、X線CT画像で解析する
- 学術研究なので、Claudeなしで本人が自分で実行・再現・説明できることが最優先
  - 最終版のマクロは、MCPに依存しない通常の .ijm にする(Fijiのメニューからも .bat からも実行できる形)
  - 例外(2026-11-29):SAP単体カラムの体積計算は Python(analysis\sapvol_*.py)で行い、macros\run_sapvol.bat から実行する(RANSAC の平面当てはめなどが .ijm では重いため)
  - パラメータは試料ごとの設定ファイルに分け、マクロはそれを読むだけにする
  - 実行のたびに、日時・入力・パラメータ・バージョン・閾値・結果をログとして保存する

## 環境
- PC:Windows、メモリ16GB(最終手段として研究室の64GB PCもあり)
- Fiji:C:\Fiji(ImageJ 2.18.0/1.54p、Java 21.0.13)。実行ファイル fiji-windows-x64.exe
- Fiji MCP Server:Claude Codeにユーザースコープで「fiji」という名前で登録済み
  - venv:C:\venvs\fiji-mcp(Python 3.14、fiji-mcp-server 0.2.0)
  - 起動用スクリプト:C:\venvs\fiji-mcp\run_fiji_mcp.py
    - C:\Fiji\java\win64 にJDKが2つあるため、Fijiと同じ zulu21.54 を指定している
    - 最大メモリは -Xmx12g(環境変数 FIJI_MAX_HEAP で変更可)
  - FIJI_MODE=headless。ダイアログを使うプラグインが失敗したら gui で再試行する
  - health_check というツールはない。動作確認には get_state を使う
- **Fijiマクロは日本語パスで止まる。** ファイル名・フォルダ名に日本語を使わない
- データはD:(外付けSSD)にある。解析中は外さない

## フォルダ
- D:\SAP_VolumeCalculate:データと今後の作業フォルダ
- D:\SAP_VolumeCalculate\macros:マクロと .bat
  - マクロは自分の1つ上のフォルダ(D:\SAP_VolumeCalculate)を baseDir にして、入力と出力を探す
  - SAP_extract_3D.ijm だけは、#@ パラメータで入力と出力をダイアログから選ぶ
- D:\SAP_体積計算:旧フォルダ。中間データ(*_bin4.tif、*short.tif)、結果フォルダ(result_*)、CSV、文献(.ris)が残っている
- D:\SAP_VolumeCalculate\work\bin4:4×4×4縮小スタック(旧フォルダからコピー)
- D:\SAP_VolumeCalculate\analysis:Pythonの解析スクリプト 01〜08(venv:C:\venvs\sap-analysis)
- D:\SAP_VolumeCalculate\results:解析結果(Gitの対象外)。報告は docs\REPORT_20261127.md(SAP×砂)と docs\REPORT_20261129_SAPvol.md(SAP単体)
- D:\SAP_VolumeCalculate\VOXfiles:SAP単体の再構成 VOX(Rigaku)。VOX_tiff に連番TIFF、work\bin4 に縮小、params\sapvol にスキャンごとの設定、results\sapvol に結果
- 16-bitの元画像は4種とも連番フォルダとして D:\SAP_VolumeCalculate にそろっている(dry も 922 / 1184 枚)

## 判定基準の方針(2026-11-27 決定)
- 閾値は、各スキャンで実測した2相の値の中間(ISO-50)。大津法は使わない(相の量が極端に違うため)
- 湿潤ゲルと間隙水は輝度が同じなので、オープニングの半径(グラニュロメトリで決める。114 µm)で分ける
- 乾燥SAPは、局所平均と局所SDの両方で砂層の下位1%に入る塊として探す(プラトーを確認済み)
- 乾燥粒と小さいゲルの体積は、縮小画像では過小評価になる。最終値は元解像度で測る

## データ(SAP×砂、ボクセル7.1μm、カラム内径約20mm)
| データ | 形式 | 大きさ(幅×高さ×枚数) | 容量 |
|---|---|---|---|
| dry EFP | 1ファイルのTIFF、8-bit(スライス0070〜) | 2864×2864×922 | 7.6GB |
| dry ZEB | 1ファイルのTIFF、8-bit | 2864×2864×1184 | 9.7GB |
| wet EFP | 連番TIFF(0031〜0868)、16-bit | 2736×2864×838 | 13GB |
| wet ZEB | 連番TIFF(0104〜1412)、16-bit | 2832×2864×1309 | 20GB |

注意点:
- dryは8-bit、wetは16-bit。閾値は別々に決める
- TIFFに記録されたボクセルサイズは誤り(0.1cm)。7.1μmを設定ファイルで指定する
- dryは4GB超のImageJ形式TIFF(BigTIFFではない)。一般のTIFFリーダーは1枚目しか読めない。Fijiでも丸ごとは開かず、1枚ずつ読む(savving_over4GB_Log.txt に raw で開くための情報あり)
- 乾燥と湿潤は同じカラムだが、撮影の間に装置から外したため回転のずれがある。画像の幅と開始スライス番号も違う
- SAP単体の試料は下の「SAP単体カラム」を参照

## 解析の方針(SAP×砂)
- スタックを分割せず1回で全体を処理する
- 10GB級のスタックを丸ごとメモリに開かない。縮小は bin_sequence.ijm のように1枚ずつ読みながら行う
- XYを1/4に縮小して粗く検出する(3Dオープニング、3D連結成分のサイズフィルタ、壁際フィルタ、opening by reconstruction)。そのあと、元の解像度でSAPの輪郭を測り直す
- 使うプラグイン:MorphoLibJ(update site「IJPB-plugins」)、3D Objects Counter

## SAP単体カラム(2026-11-29 決定)
- データ:Rigaku CT の VOX(Vox1999a:テキストヘッダ + 生の uint16)。ボクセル 28 µm。1スキャンに3本のアクリル管(内径約 19.9 mm、管厚約 2.09 mm)
- 条件は params\scan_conditions.csv(スキャン名 = 撮影日時)。条件はスキャン単位で、3本は同じ条件の反復。反復は蓋の上のマーカー(ring / card / rubber / none)で区別し、params\sapvol\markers.csv と replicates.csv に記録
- *_PREVIEW.VOX は断面1枚だけの試し画像。体積には使えない
- 判定基準(数える範囲は明るさで見えない所を形で決める)
  - 管の内壁:外面に RANSAC で円 → 内径 = 外径 − 2.09 mm(ゲルが壁から離れて内面が見えればその実測値)
  - 蓋の下面:上面に RANSAC で平面 + 蓋の厚さ。厚さはカラムごとに「PLA→すき間」の境目で実測(26本で 2.065 ± 0.020 mm)、測れなければ 2.06 mm
  - 下端:台座の上面 = メッシュの下面。カラム内で ゲル→台座 の中間値を横切る高さに 3本まとめて平面を当てはめ、メッシュ厚 0.06 mm(仮定)上で切る
  - しきい値:ISO-50(蓋の上の空気とカラム中ほどのゲル)。オープニング半径 114 µm
- 再構成するときは、下は台座の上面より 1 mm 以上下まで、上は蓋の上 5 mm 以上を範囲に入れる(下端とマーカーが切れないように)

## 作業の進め方
- 確認用のスクリーンショットは1回のテストで最大2枚まで。確認は体積やCSVの数値を中心にする
- 大きな画像と結果フォルダはGitに入れない
