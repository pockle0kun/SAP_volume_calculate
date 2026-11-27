# SAP体積計算プロジェクト

## 研究の目的
- 北大 土壌保全学研究室の卒業研究。土の中での高吸水性ポリマー(SAP)の膨潤を、X線CT画像で解析する
- 学術研究なので、Claudeなしで本人が自分で実行・再現・説明できることが最優先
  - 最終版のマクロは、MCPに依存しない通常の .ijm にする(Fijiのメニューからも .bat からも実行できる形)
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
- D:\SAP_体積計算:既存のマクロ(SAP_extract_3D.ijm, SAP_extract_v2.ijm, SAP_refine_fullres.ijm, bin_sequence.ijm, bin_sequence2.ijm, crop_dry_particles.ijm, phase_fractions.ijm, SAP_run_short_001-100.ijm)。日本語パスなので、使うときはこちらへ移す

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
- 今後、SAP単体の試料(アクリルカラム、ボクセル約28μm、約710×710×710、16-bit)も追加予定

## 解析の方針(SAP×砂)
- スタックを分割せず1回で全体を処理する
- 10GB級のスタックを丸ごとメモリに開かない。縮小は bin_sequence.ijm のように1枚ずつ読みながら行う
- XYを1/4に縮小して粗く検出する(3Dオープニング、3D連結成分のサイズフィルタ、壁際フィルタ、opening by reconstruction)。そのあと、元の解像度でSAPの輪郭を測り直す
- 使うプラグイン:MorphoLibJ(update site「IJPB-plugins」)、3D Objects Counter

## 作業の進め方
- 確認用のスクリーンショットは1回のテストで最大2枚まで。確認は体積やCSVの数値を中心にする
- 大きな画像と結果フォルダはGitに入れない
