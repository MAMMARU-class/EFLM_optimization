## 3D biped

Run `python build_biped.py` to regenerate `biped.xml` from the single-leg template `leg.xml`. Run `python view_model.py` to view the biped. The rail RL task still uses leg.xml.

Reference: ../figs/body_hip_motor_thigh_connection.png. Body CAD origin is world zero. CAD +X is left (world +Y), +Y is up (world +Z), +Z is forward (world +X). Motor origins are at ?12 mm on CAD X. The additional 40.2 mm gives hip origins at ?52.2 mm. Left uses mirrored leg meshes. Right motor is rotated 180 degrees about CAD Y. The two motors are fixed to the trunk. Mass properties come from body_biped and hip_motor JSON plus the leg template. The body is fixed for inspection, without the test boom or floor. Both legs use the template pose, passive sliders and pin constraints. The RL force law is external to this XML.

## Single-leg template

# MuJoCo 脚モデル

`boom` は body 原点に固定した均質な薄い円盤です。半径 0.090 m、質量 0.400 kg、重心は body 原点、円盤面は XZ 平面、中心軸は Y です。MATLAB Multibody 用の重心まわりの主慣性は、body の XYZ 順で `[0.000810, 0.001620, 0.000810] kg·m²`、慣性乗積はすべてゼロです。円柱表示の厚み 5 mm は描画用です。円盤は接触判定から除外しています。寸法と質量は `parameters.json` の `boom` にあります。

背景は暗めのグレーのグラデーション、body と thigh は同じグレー、shank/toe は濃いグレー、spring_link はシルバーです。輪郭が見える程度に照明を補っています。STL が一体メッシュのため、リンク内の金具やボルトの個別塗り分けは行っていません。

足先には黄色の円柱パッド（直径 25 mm）を追加しました。提示された CAD 寸法に従い、C から 80 mm の端部軸がパッド中心です。半径を含む先端は C から 92.5 mm です。厚みは未指定のため 18 mm とし、`toe_pad.width_m` で変更できます。軸はローカル Y 方向、toe に固定、接触は有効です。追加パッドの質量は未指定のため、toe の明示的な CAD 慣性・質量を維持しています。

`leg.xml` を MuJoCo で開くか、このフォルダで `python view_model.py` を実行してください。Python パッケージ `mujoco` が必要です。設定変更後は `python build_model.py` で XML を再生成します。

world 原点は body の CAD 原点です。body は固定し、脚は XZ 平面内で動きます。股関節・膝・足首は Y 軸回転、spring_link は回転と直動の組み合わせです。直動側の端点を toe の D に connect 拘束で接続しています。床は含めず、メッシュの接触は無効です。モータ入力は各関節のトルク [N m] で、初期値はゼロです。

STL の座標は既に m 単位なので拡大縮小していません。body、thigh、shank、toe の質量・重心・完全な慣性テンソルは info の JSON から取得します。CAD 座標と関節座標が一致する前提を引き継いでいます。

## info の質量特性と座標

MuJoCo は各 JSON から質量、重心 XYZ、重心まわりの慣性テンソル6成分を SI 単位に換算して使います。2D 用 CSV と CAD のグローバル原点まわりの慣性は使用しません。

L1 の O→B を 150→130 mm、O→A を 120→107 mm に変更したときに移動したのは thigh 内の接続点 B と A です。STL の股関節軸は XZ 投影上でローカル原点 O と一致し、thigh の重心に寸法差を加える必要はありません。body から O への Y=-37.70 mm の移動は thigh 全体に適用されます。body の CAD メッシュと慣性は同じ固定フレームで回転します。

spring_link の質量 84 g と慣性を upper に集約します。一体の CAD レポートと upper STL が同じ座標系を使うと仮定し、シリンダ軸を合わせるための Y=-15.50 mm をメッシュと重心に適用しました。補正後の重心は A 基準で (67.478, -0.087, -1.005) mm です。並進補正なので重心まわりの慣性テンソルはそのまま使います。CAD アセンブリの座標変換は未提供のため、STL とレポートの原点・軸の完全な一致は未確認です。

## 推定値と未設定項目

body は取り付け面を thigh 側へ向けるため、CAD 部品を Z 軸まわりに 180° 回転しています（`body_cad_rotation_deg`）。固定子 body_cad にメッシュと慣性をまとめて置きます。追加の CAD 画像に示された原点平面間 37.70 mm に合わせ、股関節 O（thigh 原点）を body 原点から Y=-37.70 mm に配置しています（`hip_origin_in_body_m`）。脚全体がこの平行移動を継承します。body 原点は world の (0,0,0)、股関節 O は (0,-0.0377,0) です。取り付け方向とオフセット符号は参照画像から判断しています。

関節間距離は既存シミュレータ `common/parameters/robot_parameters.m` と提示 CAD 寸法に合わせています。O→B は 130 mm、O→A は 107 mm、B→C は 140 mm、C→足先軸は 80 mm、C→D は逆向きに 30 mm です。既存シミュレータの L4=110 mm は D→足先軸の長さで、C→足先軸は L4−LB=80 mm です。MuJoCo のコンパイル後の site 間距離でも上記の値を確認しました。初期角度は写真からの推定値です。ばね A→D の初期長は 137.763 mm、既存シミュレータの基準長 L3 は 135 mm です。ばね力とストローク限界は未実装です。

黄色パッドの最新寸法は外径25 mm・内径16 mm・厚み15 mmです。64個の凸セクターで中空円筒を構成し、接触形状にも穴を反映しています。

spring_lower には実部品の質量を割り振りません。MuJoCo は関節を持つボディのゼロ質量・ゼロ慣性を拒否するため、数値上のみ質量 1 mg と対角慣性 1e-10 kg·m² を設定しています。直動関節の数値安定化に armature 0.001 kg を設定しています。この値はリンク質量や重力には加わりませんが、伸縮方向の加速度に影響します。ばね力・予圧・ストローク限界は未設定です。

MuJoCo 4.0.1 でコンパイルした質量・重心・慣性を JSON と照合しました。2000 ステップ（2 秒）の無入力実行で警告はゼロ、D の接続点誤差は最大約 0.085 mm でした。初期姿勢は `preview.png` に保存しています。

XML の仕様: https://mujoco.readthedocs.io/en/latest/XMLreference.html
