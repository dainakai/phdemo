# ParticleHolography.jl real-data tutorial

[English](README.md)

[![Tutorial smoke test](https://github.com/dainakai/phdemo/actions/workflows/CI.yml/badge.svg)](https://github.com/dainakai/phdemo/actions/workflows/CI.yml)
[![ParticleHolography docs](https://img.shields.io/badge/ParticleHolography-v1_docs-blue)](https://dainakai.github.io/ParticleHolography.jl/stable/)
[![DOI](https://img.shields.io/badge/DOI-10.1016%2Fj.softx.2025.102056-blue)](https://doi.org/10.1016/j.softx.2025.102056)

`phdemo` は、[ParticleHolography.jl v1](https://github.com/dainakai/ParticleHolography.jl)を実際の二眼ホログラムへ適用する公式チュートリアルです。
このリポジトリだけで、同梱データの確認、前処理、カメラ校正、位相回復、三次元再構成、粒子検出、追跡までを一通り実行できます。

ホログラフィの原理や各APIの説明は[ParticleHolography.jlのドキュメント](https://dainakai.github.io/ParticleHolography.jl/stable/)が担当し、このリポジトリは再現可能な実データ解析を担当します。

## このチュートリアルでできること

- 100組の1024×1024二眼ホログラムを、CPU、Apple Metal、NVIDIA CUDAのいずれかで処理できます。
- 二枚のホログラムから位相を回復し、`Float32`の三次元強度体積と`N0f8`の最小強度投影像を一度の深さ走査で生成できます。
- 校正用画像から二眼カメラ間の歪み補正係数を求め、粒子座標と粒径をJSONへ保存できます。
- 連続フレームの粒子をLabonté法で対応付け、軌跡をJSONへ保存できます。
- YAML設定と一つのCLIを使うため、バックエンドを変えても解析手順は変わりません。

```mermaid
flowchart LR
    A[00_img<br>二眼ホログラム] --> B[doctor / smoke<br>入力と環境を確認]
    A --> C[background<br>任意の背景除去]
    A --> D[calibrate<br>カメラ校正]
    A --> E[process<br>位相回復・再構成・検出]
    C --> E
    D --> E
    E --> F[03_particles<br>04_bin / 05_xyproj]
    F --> G[track<br>07_trajectories]
```

## 収録データ

`20250121/00_img`には約203 MiBの入力データが含まれています。
各シーンにはC001とC002の画像があり、`configs/sample.yaml`ではC002をcamera 1、C001をcamera 2として扱います。

| シーン | 内容 | 二眼ペア数 | 用途 |
|---|---|---:|---|
| `C001H001S0010`と`C002H001S0010` | 水滴の時系列ホログラム | 100 | 再構成、検出、追跡 |
| `C001H001S0008`と`C002H001S0008` | 校正用ホログラム | 1 | カメラ間の歪み補正 |

時系列画像は、実験室のアクリルチャンバー内を沈降する水滴を二台のカメラで同時撮影したものです。
校正シーンは、計測体積の中央に置いた70 µmのランダムドットパターンを撮影しています。

入力画像は変更せず、生成物は`20250121/01_bkgrem`以降へ保存します。
生成物のディレクトリはGitの追跡対象外です。

## 必要な環境

- Julia 1.10以降
- CPU実行では追加のGPUパッケージは不要
- Metal実行ではApple silicon、macOS 14以降、[Metal.jl 1.10以降](https://metal.juliagpu.org/stable/)
- CUDA実行では動作するNVIDIA GPUと[CUDA.jl 6](https://cuda.juliagpu.org/stable/)

CPUでも全処理を実行できますが、1024×1024×1024の再構成は時間がかかります。
最初に小さな`smoke`を実行し、全解像度では`process --limit 1`から始めてください。

## インストール

ParticleHolography.jl v1公開後は、このリポジトリだけをcloneし、`Project.toml`から依存関係を解決します。
ParticleHolography.jlを別にcloneする必要はありません。

```bash
git clone https://github.com/dainakai/phdemo.git
cd phdemo
julia --project=. -e 'using Pkg; Pkg.instantiate()'
```

### v1公開前のPRを試す場合

公開前に[ParticleHolography.jl PR #90](https://github.com/dainakai/ParticleHolography.jl/pull/90)と組み合わせて確認する場合だけ、開発版を一時的に指定します。

```bash
julia --project=. -e 'using Pkg; Pkg.add(Pkg.PackageSpec(url="https://github.com/dainakai/ParticleHolography.jl", rev="codex/v1.0.0")); Pkg.instantiate()'
```

この操作で生成されるローカルの`Manifest.toml`はGitの追跡対象外です。
通常利用では実行しないでください。

## 最初の動作確認

まずヘルプ、入力診断、小規模な通し処理を実行します。

```bash
julia --project=. bin/phdemo.jl --help
julia --project=. bin/phdemo.jl doctor --config configs/sample.yaml --backend cpu
julia --project=. bin/phdemo.jl smoke  --config configs/sample.yaml --backend cpu
```

`doctor`は次の項目を確認します。

- YAML設定とデータセットの絶対パス
- 選択中の入力段階と二眼ペア数
- 二枚の画像サイズが一致し、正方形であること
- 選択したバックエンドが利用できること
- 校正係数の有無
- 設定した再構成体積とMinIPに必要なメインメモリまたはVRAM

同梱設定では`paired frames: 100`と`image shape: (1024, 1024)`が表示されます。
`memory check`が安全でない場合、全解像度の計画は確保前に停止します。

`smoke`は先頭ペアの中央64×64だけを使い、位相回復1反復と4スライスの再構成、二値化、膨張処理までを実行します。
これは環境と処理経路の確認であり、科学的な解析結果ではありません。

## 基本の実行順序

背景除去を使わない同梱設定では、次の順序で実行します。

```bash
# 1. 入力、バックエンド、メモリを確認
julia --project=. bin/phdemo.jl doctor --config configs/sample.yaml --backend cpu

# 2. 小規模な通し処理
julia --project=. bin/phdemo.jl smoke --config configs/sample.yaml --backend cpu

# 3. 校正係数を作成
julia --project=. bin/phdemo.jl calibrate --config configs/sample.yaml --backend cpu

# 4. まず1フレームだけ処理
julia --project=. bin/phdemo.jl process --config configs/sample.yaml --backend cpu --limit 1

# 5. 問題がなければ全100フレームを処理
julia --project=. bin/phdemo.jl process --config configs/sample.yaml --backend cpu

# 6. 粒子を追跡
julia --project=. bin/phdemo.jl track --config configs/sample.yaml
```

`calibrate`と全解像度の`process`はCPUでも実行できますが、長時間かかる可能性があります。
MetalまたはCUDAを利用する場合は、上の`--backend cpu`だけを変更します。

| コマンド | 主な入力 | 主な出力 | バックエンド |
|---|---|---|---|
| `doctor` | 設定、選択中の入力画像 | 端末上の診断 | CPU / Metal / CUDA |
| `smoke` | 先頭の二眼ペア | 端末上の要約 | CPU / Metal / CUDA |
| `background` | `00_img`の全ペア | `01_bkgrem` | CPU |
| `calibrate` | 校正シーンの先頭ペア | `02_calibration` | CPU / Metal / CUDA |
| `process` | 選択中の入力と校正係数 | `03_particles`、`04_bin`、`05_xyproj` | CPU / Metal / CUDA |
| `track` | `03_particles`のJSON | `07_trajectories` | CPU |

### 背景除去を使う場合

背景除去は任意です。
次のコマンドは、背景推定に使う画像を先頭20ペアへ制限したうえで、全100ペアの背景除去画像を書き出します。

```bash
julia --project=. bin/phdemo.jl background --config configs/sample.yaml --limit 20
```

完了後に`configs/sample.yaml`の`use_background_removed`を`true`へ変更し、`doctor`と`smoke`をもう一度実行してください。
`calibrate`は常に`00_img`の校正画像を使い、`process`だけが`use_background_removed`に応じて入力を切り替えます。

### カメラ校正

`calibrate`は校正シーンを二つのカメラ位置から再構成し、PIV変位マップから12個の二次歪み補正係数を求めます。

```bash
julia --project=. bin/phdemo.jl calibrate --config configs/sample.yaml --backend cpu
```

`camera1_projection.png`、`camera2_projection.png`、`coeffs.txt`が`02_calibration`へ保存されます。
CUDAはPIV計算もGPUで実行し、CPUとMetalは同じCPU参照実装を使います。

補正前後の変位マップを目視確認する場合は、Plots.jlを追加して`--verbose`を指定します。

```bash
julia --project=. -e 'using Pkg; Pkg.add("Plots")'
julia --project=. bin/phdemo.jl calibrate --config configs/sample.yaml --backend cpu --verbose
```

この場合は`before_BA.png`、`after_BA.png`、`adjusted_image.png`も校正ディレクトリへ保存され、平均絶対残差が端末へ表示されます。

### 位相回復、三次元再構成、粒子検出

`process`は校正係数でcamera 2を補正し、二眼位相回復、三次元再構成、暗粒子の二値化、膨張処理、連結成分検出、粒径推定を順に実行します。

```bash
julia --project=. bin/phdemo.jl process --config configs/sample.yaml --backend cpu --limit 1
```

位相回復計画と再構成計画はフレームごとに作り直さず、一度作って再利用します。
`Float32`体積と`N0f8` MinIPも別々に再構成せず、一回の深さ走査から生成します。
約4 GiBになる全体積をフレームごとにファイル保存することはせず、体積は粒子検出に使い、MinIPと検出結果を保存します。
再構成体積そのものを保持したい場合は、[再構成API](https://dainakai.github.io/ParticleHolography.jl/stable/guides/reconstruction/)から`reconstruct`の戻り値を取得してください。

### 粒子追跡

`track`はフレーム別の粒子UUIDと座標をLabonté法で結び、設定した最小長以上の軌跡を保存します。

```bash
julia --project=. bin/phdemo.jl track --config configs/sample.yaml
```

追跡条件だけを変えた場合は、再構成せずに`track`だけを再実行できます。

## バックエンドの選択

CPUは追加設定なしで使えます。

```bash
julia --project=. bin/phdemo.jl smoke --backend cpu
```

GPUを使う場合は、phdemoの環境へ対応パッケージを追加します。

```bash
# NVIDIA GPU
julia --project=. -e 'using Pkg; Pkg.add("CUDA")'
julia --project=. -e 'using CUDA; CUDA.functional() || error("CUDA is not functional")'
julia --project=. bin/phdemo.jl smoke --backend cuda

# Apple-silicon Mac
julia --project=. -e 'using Pkg; Pkg.add("Metal")'
julia --project=. -e 'using Metal; Metal.functional() || error("Metal is not functional")'
julia --project=. bin/phdemo.jl smoke --backend metal
```

| バックエンド | 配列とFFT | 校正PIV |
|---|---|---|
| CPU | 通常のJulia配列と[FFTW.jl](https://github.com/JuliaMath/FFTW.jl) | CPU |
| Metal | [Metal.jl](https://metal.juliagpu.org/stable/)の`MtlArray`とAbstractFFTs実装 | CPUフォールバック |
| CUDA | [CUDA.jl](https://cuda.juliagpu.org/stable/)の`CuArray`とcuFFT | CUDAカーネル |

CLIは最初にParticleHolography.jlのプロセス全体の既定バックエンドを設定します。
以後の位相回復、再構成、二値化コードは共通です。
配列とFFTは選択したバックエンド上で実行され、ファイル保存、Metalの校正PIV、連結成分の一部は明示的にCPUへ戻ります。

詳細は[バックエンドの選び方](https://dainakai.github.io/ParticleHolography.jl/stable/getting-started/backends/)と[性能・メモリガイド](https://dainakai.github.io/ParticleHolography.jl/stable/guides/performance/)を参照してください。

## 設定ファイル

新しい実験では`configs/sample.yaml`をコピーし、コピー先を`--config`へ渡してください。
`dataset_root`の相対パスは、実行時のカレントディレクトリではなくYAMLファイルの場所を基準に解決されます。

光学距離の単位はすべてµmです。
画像配列の添字は`(row, column) = (y, x)`、保存される粒子座標は`[x, y, z, diameter]`です。

| 設定 | 意味 |
|---|---|
| `dataset_root` | `00_img`と生成物を置くデータセットのルート |
| `scene` | 再構成と追跡に使う時系列シーン |
| `calibration_scene` | 二眼カメラの歪み補正に使うシーン |
| `camera1_prefix`, `camera2_prefix` | 各カメラのディレクトリ接頭辞 |
| `use_background_removed` | `false`なら`00_img`、`true`なら`01_bkgrem`を`process`へ入力 |
| `optical.wavelength` | 光の波長 |
| `optical.pixel_pitch` | 画像面の1画素の寸法 |
| `optical.front_distance` | camera 1から再構成体積の手前面までの距離 |
| `optical.calibration_distance` | camera 1から校正体積の手前面までの距離 |
| `optical.slice_spacing` | 再構成スライス間隔 |
| `optical.slices` | 再構成スライス数 |
| `optical.phase_distance` | 二つのホログラム面の伝搬距離差 |
| `processing.phase_iterations` | 二眼位相回復の反復数 |
| `processing.threshold_8bit` | 0から255で指定する暗粒子の検出閾値 |
| `processing.dilations` | 三次元二値体積の膨張回数 |
| `processing.background_frames` | `--limit`省略時に背景推定へ使うペア数 |
| `calibration.*` | 校正体積とPIV探索窓の設定 |
| `smoke.*` | 小規模確認の切り出し幅とスライス数 |
| `tracking.max_distance` | 隣接フレームで対応を許す最大距離 |
| `tracking.dim3weight` | Labonté法の第三座標に対する距離重み |
| `tracking.minimum_length` | 保存する軌跡の最小フレーム数 |

再構成範囲は`front_distance`から`slice_spacing × (slices - 1)`だけ奥へ続きます。
`threshold_8bit`は読み込み時に0から1へ変換されます。

### 設定を変えた後の再実行位置

| 変更した設定 | 再実行する最初の処理 |
|---|---|
| `background_frames`、背景除去の利用有無 | 必要なら`background`、続いて`doctor`と`smoke` |
| 校正距離、校正スライス、PIV探索窓 | `calibrate` |
| 波長、画素寸法、再構成距離、スライス、位相回復 | `doctor`、続いて`smoke`と`process` |
| 検出閾値、膨張回数 | `process` |
| 追跡距離、座標重み、最小軌跡長 | `track` |

`calibrate`または`process`からやり直した場合は、その結果を使う後続処理も再実行してください。

## 生成されるファイル

```text
20250121/
├── 00_img/                         # 同梱の入力画像
├── 01_bkgrem/                      # 背景除去画像、任意
├── 02_calibration/C000H001S0008/
│   ├── coeffs.txt                  # 12個の二次歪み補正係数
│   ├── camera1_projection.png
│   └── camera2_projection.png
├── 03_particles/C000H001S0010/    # フレーム別の粒子JSON
├── 04_bin/C000H001S0010/          # 二値化したMinIP
├── 05_xyproj/C000H001S0010/       # N0f8のMinIP
└── 07_trajectories/C000H001S0010/
    ├── trajectory_paths.json       # 軌跡ごとの粒子UUID列
    └── all_particles.json          # 全フレームの粒子辞書
```

`process --limit N`は先頭Nペアだけを処理します。
同名ファイルは上書きしますが、以前の実行で作った余分なフレームは自動削除しません。
条件を変更して本解析をやり直す場合は、対象の生成物を退避または削除してから実行してください。

## プログラムから使う

CLIと同じ処理はJuliaからも呼び出せます。

```julia
using PhDemo

config = load_config("configs/sample.yaml")
doctor(config; backend_name=:cpu)
smoke(config; backend_name=:cpu)

# calibrate(config; backend_name=:cpu)
# process_frames(config; backend_name=:cpu, limit=1)
# track(config)
```

解析処理そのものを組み替える場合は、[ParticleHolography.jlのワークフロー](https://dainakai.github.io/ParticleHolography.jl/stable/concepts/workflow/)と[APIリファレンス](https://dainakai.github.io/ParticleHolography.jl/stable/reference/)を参照してください。

## よくある問題

### `ParticleHolography` v1を解決できない

v1がまだGeneralレジストリへ登録されていない場合は、[v1公開前のPRを試す場合](#v1公開前のprを試す場合)の開発版指定を使ってください。
公開後は開発版を追加せず、`Pkg.instantiate()`だけで導入できます。

### 入力画像が見つからない

`dataset_root`はYAMLファイルからの相対パスです。
`use_background_removed: true`の場合は、先に`background`を実行して`01_bkgrem`を作成してください。

### `process`が校正係数不足で停止する

`process`より先に`calibrate`を実行してください。
係数は`02_calibration/<scene>/coeffs.txt`へ保存されます。

### MetalまたはCUDAを選択できない

対応パッケージをphdemo環境へ追加し、`Metal.functional()`または`CUDA.functional()`を確認してください。
詳しい確認方法は[ParticleHolography.jlのトラブルシューティング](https://dainakai.github.io/ParticleHolography.jl/stable/troubleshooting/)にあります。

### メモリ診断で停止する

1024×1024×1024の`Float32`体積だけで約4 GiBあり、さらにFFT作業領域、波面、MinIPが必要です。
`optical.slices`を減らすか、空きメモリの多いバックエンドへ切り替えてください。
診断を無効化する前に、[メモリ見積もりの説明](https://dainakai.github.io/ParticleHolography.jl/stable/guides/performance/)を確認してください。

### `track`に二フレーム以上必要と表示される

追跡には少なくとも二つの粒子JSONが必要です。
`process --limit 2`以上を実行してください。

## 旧スクリプトからの移行

旧版の`include("src/proc.jl")`形式は、実行順序とCUDAへ強く依存していたため廃止しました。
現在は日付、シーン、光学条件をYAMLへ集約し、次のCLIへ置き換えています。

| 旧処理 | v1チュートリアル |
|---|---|
| 背景除去スクリプト | `phdemo.jl background` |
| bundle adjustment | `phdemo.jl calibrate` |
| 位相回復、再構成、検出 | `phdemo.jl process` |
| 粒子対応付け | `phdemo.jl track` |

## テストと開発

CPUの入力診断と小規模な通し処理は次のコマンドでテストできます。

```bash
julia --project=. --startup-file=no test/runtests.jl
```

Actionsの`Tutorial smoke test`も同じテストを実行します。
`workflow_dispatch`では`particle_holography_rev`へブランチ、タグ、またはコミットSHAを指定し、任意のParticleHolography.jl版と組み合わせて確認できます。

## 参考資料

- [10分で試すCPUクイックスタート](https://dainakai.github.io/ParticleHolography.jl/stable/getting-started/quickstart/)
- [パラメータと単位](https://dainakai.github.io/ParticleHolography.jl/stable/getting-started/parameters/)
- [インラインホログラフィの原理](https://dainakai.github.io/ParticleHolography.jl/stable/whats_inline_holography/)
- [再構成](https://dainakai.github.io/ParticleHolography.jl/stable/guides/reconstruction/)
- [粒子検出と追跡](https://dainakai.github.io/ParticleHolography.jl/stable/guides/detection-tracking/)
- [SoftX論文](https://doi.org/10.1016/j.softx.2025.102056)

## ライセンス

このリポジトリは[MIT License](LICENSE)で公開しています。
収録データや結果を研究で利用する場合は、上記のSoftX論文を参照してください。
