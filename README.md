# codedexposure-lab

Mô hình đồ chơi **chính xác tuyệt đối** (thư viện chuẩn thuần, mọi số
bằng `fractions.Fraction`) của **coded exposure và thông tin Fisher**:
*một máy ảnh chỉ được đọc ra K con số thì giữ lại bao nhiêu thông tin
về một tham số vật lý — và mặt nạ nhị phân tối ưu trông như thế nào?*
Lấy cảm hứng từ abstract của arXiv:2612.39460 — *When Image-Optimal
Measurements Discard Physics: Separation and Optimal Coded Exposures*
(João F. C. Mota, Shubham Saxena, Filipe Vilela, nộp 23/12/2026).

> Chỉ đọc abstract. Repo này **không** tái lập hệ thống hay bất kỳ số
> liệu nào của tác giả (46% thông tin với 6 read-out so 0,06% của 6
> khung video, phân biệt chất lỏng 97% so 55%/53%, là khẳng định của
> tác giả). Nó tự định nghĩa một mô hình rời rạc nhỏ mà mọi mã tối ưu
> đều tính exact bằng DP tập con / DP khoảng, để soi cơ chế.

## Mô hình

- `N` ô pixel-thời gian. Ô `i` phát photon Poisson tốc độ `r_i(θ)`;
  tỉ số đáp ứng `s_i = r_i'(θ)/r_i(θ)`.
- Một read-out là **mặt nạ nhị phân**: cộng số photon của các ô được
  chọn, mỗi photon đếm tối đa một lần, trọng số bằng nhau. Thông tin
  Fisher của một read-out trên tập `S`:
  `(Σ_{i∈S} r_i s_i)² / Σ_{i∈S} r_i`.
- `K` read-out là một **phân hoạch** của một tập con các ô (được phép
  bỏ ô). Đọc từng ô riêng cho thông tin đầy đủ `Σ r_i s_i²`.
- Tuỳ chọn: nhiễu đọc Gaussian phương sai `σ²` mỗi read-out đổi mẫu
  số thành `Σ r_i + σ²`. Mã **phân số** chia photon của một ô giữa các
  read-out theo trọng số; mã nhị phân là trường hợp trọng số ∈ {0,1}.
- Đối chứng: read-out tối ưu cho ảnh (giữ `K` ô phương sai cảnh cao
  nhất, đọc riêng), khung video (mỗi khung cộng mọi pixel), mặt nạ
  ngẫu nhiên, tách nhóm tham lam (greedy split).

## Phát hiện chính (benchmark 9 bảng, ~63 giây)

- **"Dưới K/N" là chuyện tương quan, không phải định luật.** Census
  toàn bộ 40.320 cách gán đáp ứng `0, 1/2, …, 7/2` cho 8 ô xếp theo
  phương sai cảnh: trung bình phần thông tin giữ lại của read-out tối
  ưu cho ảnh **đúng bằng K/N** (đối xứng hoán vị), nhưng phân phối lệch:
  dưới K/N trong 62,5% cách gán ở K=1, 50,0% ở K=2, 48,6% ở K=4.
  Cực trị mới là câu chuyện: đáp ứng ngược chiều phương sai thì K=2
  chỉ giữ **1/140 ≈ 0,71%**, trong khi mã tối ưu giữ **27/28 ≈
  96,43%**; đáp ứng cùng chiều thì ảnh giữ 60,71% — mã tối ưu vẫn
  96,43% như cũ.
- **Dấu vết tổng-bằng-không giết khung video tuyệt đối.** Mẫu không
  gian lưỡng cực `(+2,+1,−1,−2)` nhân suy giảm thời gian, 24 ô:
  6 khung video giữ **0,00%** (cộng pixel triệt tiêu exact), top-6 ô
  phương sai cao giữ 19,13% (dưới K/N=25%), còn mã tối ưu giữ
  40/97 ≈ 41,24% ở K=1, 80/97 ≈ 82,47% ở K=2, 97,21% ở K=6 và
  484/485 ≈ 99,79% ở K=12.
- **Mã tối ưu là lượng tử hoá 1 chiều theo đáp ứng.** Census hạt giống
  cố định: phân hoạch tối ưu không ràng buộc luôn đạt được bằng các
  nhóm **liên tục theo thứ tự s** (0/200 ca lệch), mặt nạ K=1 tối ưu
  luôn là **ngưỡng theo s** (`{s≥t}` hoặc `{s≤t}`, 0/300 ca lệch), và
  lợi ích biên của read-out **giảm dần** (0/100 hồ sơ không lõm).
  Cơ chế: Fisher của nhóm = `Σ r s²` trừ phương sai có trọng số của
  `s` trong nhóm.
- **Chia pixel giữa các mã không thêm thông tin — kể cả hai tham số.**
  Mã phân số chia đôi thắng mã nhị phân tốt nhất **0/40** hồ sơ (bằng
  exact cả 40), chia ba **0/20**; với tiêu chí D-optimality hai tham
  số cũng **0/40** (bằng exact cả 40). Mã nhị phân không phải xấp xỉ
  của mã phân số; nó là nghiệm tối ưu.
- **Bỏ ô là một phần của mã.** Ví dụ dấu hỗn hợp: K=1 bỏ ô được 4,50
  so 0,00 nếu ép dùng hết; K=2 được 9,00 so 6,30. Census 120 hồ sơ:
  bỏ ô giúp nghiêm ngặt ở 119/120 ca K=1 và 112/120 ca K=2, mức giúp
  lớn nhất 72,86% thông tin đầy đủ.
- **Nhiễu đọc làm số read-out tối ưu hữu hạn.** Ép dùng đúng K
  read-out phủ hết ô: σ²=0 thì K=8 tốt nhất, σ²=1/4 → K=4, σ²=1 hoặc
  4 → K=3, σ²=16 hoặc 64 → K=2; dùng K=8 ở σ²=1 còn tệ hơn K=1
  (17,5 so 21,78). Thêm photon khôi phục dần: ở σ²=4, thang photon
  ×1/×4/×16/×64 cho K tối ưu 3/3/4/6 và giữ 52,21/76,55/89,85/95,99%
  thông tin đầy đủ không nhiễu.
- **Mã thiết kế sai điểm tham số sụp đổ bất đối xứng.** Dịch chuyển
  đáp ứng thật khỏi điểm thiết kế 0,5: giữ 94,57% so oracle 95,11%;
  dịch 1: 85,00% so 89,17%; dịch 2: **34,09% so 89,77%** — nhóm thiết
  kế chứa cả hai phía của điểm 0 nên tự triệt tiêu, trong khi oracle
  gần như không mất gì.
- **Tham lam và ngẫu nhiên đều thua rõ.** Tách nhóm tham lam dưới tối
  ưu ở 15/80 hồ sơ K=3 (lệch tương đối lớn nhất 7,80%); mặt nạ đơn
  ngẫu nhiên giữ trung bình 37,27% so 89,29% tối ưu, chỉ 93/255 mặt
  nạ đạt nửa mức tối ưu.
- **Chồng mặt nạ là ảo giác đếm đôi.** Lặp lại mặt nạ tốt nhất hai lần
  (đếm photon hai lần) cho Fisher 62,50 — vượt cả thông tin đầy đủ
  35,00; phân hoạch hợp lệ K=2 là 33,75. Ràng buộc "mỗi photon một
  lần" là thứ giữ bài toán trung thực.
- **Trường hợp xấu nhất theo dấu bị chặn đẹp.** Census `s=±1`, N=8:
  K=1 giữ tệ nhất đúng 50,00% (trung bình 63,67%), K=2 giữ **100%**
  mọi cấu hình dấu — hai mã đủ tách hai cực đáp ứng.

## Chạy

```bash
python3 -m unittest discover -s tests   # 22 test, ~15 giây
python3 -m benchmarks.bench             # 9 bảng, ~63 giây
```

## English summary

An exact, standard-library-only toy model of coded exposures: N
pixel-time cells with Poisson rates and response ratios s_i, K binary
read-out masks partitioning a subset of cells, Fisher information
(Σ r_i s_i)²/Σ r_i per read-out, all arithmetic in `Fraction`. Inspired
by the abstract of arXiv:2612.39460 (read in abstract only; none of the
authors' systems or numbers are reproduced). Findings: image-optimal
read-outs retain exactly K/N on average over response permutations but
as little as 1/140 when response anti-aligns with scene variance,
while optimal codes retain 27/28; a zero-sum dipole trace gives video
frames exactly 0% and coded masks 80/97 at K=2; optimal codes are
response-contiguous 1-D quantizations with threshold masks at K=1 and
diminishing marginal gains; fractional pixel splitting never beats
binary codes, even for two-parameter D-optimality; discarding cells
strictly helps in 119/120 profiles at K=1; read noise makes the
optimal read-out count finite; codes designed at a shifted parameter
value collapse to 34.09% where the oracle keeps 89.77%.

## Giấy phép

MIT — xem `LICENSE`.
