using ParticleHolography
using Images
using Glob
using Statistics
using StatsBase
using ProgressMeter
using CUDA

# 各スレッドが1ピクセルを担当し、全画像に渡って該当binをインクリメントする
# votevol:  (256, H*W) の CuArray{Int32,2}
# imgs:     (H, W, N) の CuArray{UInt8,3}  ※各画素は 0..255 を想定
function kernel_accumulate!(
    votevol, imgs, H::Int32, W::Int32, N::Int32
)
    idx = (blockIdx().x - Int32(1)) * blockDim().x + threadIdx().x
    npix = H * W

    if idx <= npix
        @inbounds begin
            # idx(1..H*W) → (i,j) へ（列優先：Juliaのカラムメジャに対応）
            i = ( (idx - 1) % H ) + 1          # row (y)
            j = ( (idx - 1) ÷ H ) + 1          # col (x)

            # votevol の列（このピクセル専用の 256-bin）= 第2次元 idx
            # 書き込みは votevol[bin, idx] で常に固定間隔(256)のストライド
            @inbounds for n in 1:N
                v = imgs[i, j, n]              # UInt8 (0..255)
                votevol[Int32(v) + 1, idx] += 1
            end
        end
    end
    return
end

# 画像群をバッチでGPUへ積み、1回のカーネルで投票
function rawmake_background_cuda(grayimglist; batch=64)
    @assert !isempty(grayimglist)
    img0 = grayimglist[1]
    H, W = size(img0)  # grayimglist が H×W の2次元配列と仮定

    # 256 × (H*W) の投票ボリューム（各ピクセルに256binの縦ベクトル）
    votevol = CUDA.zeros(Int32, 256, H*W)

    # スレッド構成：1D でピクセルを割り当て
    threads = 256
    blocks  = cld(H*W, threads)

    # 画像をメモリ事情に合わせて分割処理
    # ※ reinterpret 等で UInt8 化して (H,W,Nb) に積む
    #   元が Gray{N0f8}/0..1 の場合は、下の UInt8 化例を使う
    i = 1
    while i <= length(grayimglist)
        j = min(i + batch - 1, length(grayimglist))
        Nb = j - i + 1

        # ホスト側で (H,W,Nb) の UInt8 スタックを準備
        imgs_h = Array{UInt8}(undef, H, W, Nb)
        @inbounds for k in 1:Nb
            img = grayimglist[i + k - 1]
            # ここは元データ型に応じて最速の変換を選ぶ
            # 典型的な Gray{N0f8} → UInt8 なら以下で十分に速い:
            @inbounds for x in 1:H, y in 1:W
                # img[x,y] が 0..1 の実数の場合は round.(img.*255) を
                # UInt8 にする（N0f8 なら reinterpret でも可）
                imgs_h[x, y, k] = UInt8(round(Int, clamp(img[x, y]*255, 0, 255)))
            end
        end

        # GPUへ一括転送
        imgs_d = CuArray(imgs_h)

        # 1回のカーネルで Nb 枚ぶん集計（アトミック不要）
        @cuda threads=threads blocks=blocks kernel_accumulate!(votevol, imgs_d, Int32(H), Int32(W), Int32(Nb))

        i = j + 1
    end

    # 背景（最頻値）を決定
    # GPU上で次元1(=bin)に沿って argmax を取り、結果(1, H*W) を取り出す
    max_idx_dev = argmax(votevol, dims=1)          # CuArray{CartesianIndex{2}} か Int のビュー
    max_idx     = Array(max_idx_dev)               # ホストへ

    background = Array{Float64}(undef, H, W)
    @inbounds for y in 1:W, x in 1:H
        col = (y - 1)*H + x                        # このピクセルの列番号
        bin = (max_idx[1, col] isa CartesianIndex) ? max_idx[1, col][1] : max_idx[1, col]
        background[x, y] = (bin - 1) / 255.0
    end
    return background
end

function load_gray(path::String)
    out = channelview(Gray.(load(path)))
end

function backrem()
    date = "20250121"
    scenenum = 10

    path1 = joinpath(date, "00_img", "C002H001S" * lpad(scenenum, 4, '0'), "*.bmp")
    path2 = joinpath(date, "00_img", "C001H001S" * lpad(scenenum, 4, '0'), "*.bmp")

    savedir1 = joinpath(date, "01_bkgrem2", "C002H001S" * lpad(scenenum, 4, '0'))
    savedir2 = joinpath(date, "01_bkgrem2", "C001H001S" * lpad(scenenum, 4, '0'))
    !isdir(savedir1) && mkpath(savedir1)
    !isdir(savedir2) && mkpath(savedir2)

    files1 = load_gray.(glob(path1))
    files2 = load_gray.(glob(path2))

    imgs = length(files1)
    back1 = @time rawmake_background_cuda(files1[1:100])
    back2 = rawmake_background_cuda(files2[1:100])

    @showprogress for (idx, (file1, file2)) in enumerate(zip(files1, files2))
        img1 = file1 .- back1 .+ mean(back1)
        img2 = file2 .- back2 .+ mean(back2)

        img1 .= clamp.(img1, 0.0, 1.0)
        img2 .= clamp.(img2, 0.0, 1.0)

        save(joinpath(savedir1, lpad(idx, 6, '0') * ".png"), img1)
        save(joinpath(savedir2, lpad(idx, 6, '0') * ".png"), img2)
    end
end

backrem()