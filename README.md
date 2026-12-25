# triplyeven-lab

Phòng thí nghiệm exact cho **mã tuyến tính nhị phân triply even**: mọi từ mã
có trọng lượng Hamming chia hết cho 8. Mã là **maximal** nếu không chứa trong
một mã triply even nào khác cùng độ dài.

Nguồn cảm hứng: Koichi Betsumiya, Yusuke Kasai, Akihiro Munemasa, Yuto
Nogata, *Maximal Triply Even Binary Codes from Hermitian Unitals*,
arXiv:2612.40547 (nộp 24/12/2026). Lab chỉ đọc **abstract** của bài báo:
định nghĩa triply even/maximal, khẳng định mã đối ngẫu của mã unital
Hermitian `U_q^⊥` và bản shortening của nó là triply even khi và chỉ khi
`q ≡ 7 (mod 8)`, với tham số `[q^3+1, q^2-q+1]` và `[q^3, q^2-q]`, và khẳng
định chúng không tương đương mã thu được bằng doubling. Lab **không** tái
lập chứng minh, tính maximal của `U_q^⊥`, hay khẳng định không tương đương
doubling; unital Hermitian được dựng lại từ định nghĩa cổ điển (điểm đẳng
hướng của `x^{q+1}+y^{q+1}+z^{q+1}=0` trong `PG(2,q^2)`, block là đường
secant) để kiểm chứng tính toán trực tiếp tại `q = 3, 5, 7`.

Toàn bộ tính toán là số nguyên/bitmask exact, chỉ thư viện chuẩn Python.

## Tiêu chuẩn cơ sở

Một cơ sở `B` sinh mã triply even khi và chỉ khi:

- `wt(b) ≡ 0 (mod 8)` với mọi `b ∈ B`,
- `|supp(a) ∩ supp(b)| ≡ 0 (mod 4)` với mọi cặp `a ≠ b`,
- `|supp(a) ∩ supp(b) ∩ supp(c)|` chẵn với mọi bộ ba.

Test đối chiếu tiêu chuẩn này với brute-force toàn bộ từ mã trên 300 cơ sở
ngẫu nhiên: khớp tuyệt đối. Cả ba điều kiện đều chịu lực: có bộ ba vector
trọng lượng 8 giao từng cặp đúng 4 nhưng giao ba bằng 1, và tổng của chúng
có trọng lượng `4 (mod 8)` — bỏ điều kiện bộ ba là sai ngay.

## Phát hiện chính

- **Unital Hermitian kiểm chứng được tại q = 7.** Dựng từ đầu trên
  `GF(49)`: 344 điểm (`q^3+1`), 2.107 block trọng lượng 8, hạng của `U_7`
  là 301, mã đối ngẫu chiều đúng 43 (`q^2-q+1`), và cả ba điều kiện cơ sở
  đều đạt 0 lỗi — tức `U_7^⊥` là triply even `[344, 43]`, khớp khẳng định
  của abstract. Trọng lượng cơ sở nằm trong 120–160 (đều chia hết 8);
  20.000 từ mã ngẫu nhiên đều có trọng lượng chia hết 8, trung bình đúng
  172 = 344/2. Shortening tại 4 tọa độ kiểm tra đều cho `[343, 42]`
  triply even, khớp tham số `[q^3, q^2-q]`. Không block incidence vector
  nào trong 2.107 block mở rộng được `U_7^⊥` (bằng chứng một phần cho
  tính maximal, không phải chứng minh).
- **Biên `q ≡ 7 (mod 8)` là thật ở phía hỏng.** Tại `q = 3`: 28 điểm,
  đối ngẫu chiều 7 (công thức chiều vẫn đúng!) nhưng 5/7 vector cơ sở có
  trọng lượng `4 (mod 8)` và 12 cặp giao sai. Tại `q = 5`: 126 điểm, đối
  ngẫu chiều 21, lỗi (trọng lượng, cặp, bộ ba) = (15, 172, 649). Công
  thức chiều `q^2-q+1` đúng cả khi tính triply even hỏng — chiều không
  phải thứ phân biệt, cấu trúc trọng lượng mới là thứ phân biệt.
- **Puncture phá, shorten giữ.** Puncture `U_7^⊥` tại một tọa độ cho lỗi
  (19, 171, 969); shorten giữ nguyên tính triply even. Cùng hiện tượng ở
  quy mô nhỏ: puncture RM(1,4) cho enumerator `{0:1, 7:15, 8:15, 15:1}`,
  shorten cho `{0:1, 8:15}` triply even `[15,4]`.
- **RM(1,m) có ngưỡng sắc tại m = 4.** RM(1,3) `[8,4]` có từ trọng lượng
  4; RM(1,4) `[16,5]` enumerator `{0:1, 8:30, 16:1}`, RM(1,5) `[32,6]`
  enumerator `{0:1, 16:62, 32:1}`, RM(1,6) `[64,7]` đều triply even.
  Census toàn bộ `2^16` vector chứng minh RM(1,4) **maximal**: không
  vector nào ngoài mã mở rộng được.
- **Doubling sơ cấp hoạt động.** Từ mã doubly even độ dài `n` chia hết 8,
  phép `c ↦ (c,c)` cộng thêm `(1...1, 0...0)` cho mã triply even
  `[2n, k+1]`: Hamming `[8,4] → [16,5]` (enumerator trùng RM(1,4)),
  tổng trực tiếp `[16,8] → [32,9]`, `[24,12] → [48,13]`. Đây là bóng sơ
  cấp của generalized doubling trong abstract, không khẳng định trùng
  construction của bài báo. Doubly even không đủ: `3×Hamming [24,12]` có
  2.828 từ trọng lượng 12.
- **Chiều tối đa nhỏ và tính maximal.** Exact bằng backtracking trên
  vector trọng lượng 8: `n=8` chiều tối đa 1, `n=12` chiều tối đa 2.
  Tổng trực tiếp RM(1,4) + `[8,1]` là `[24,6]` maximal (census mọi ứng
  viên trọng lượng 8/16/24: 0 mở rộng). Greedy có seed chỉ dùng từ trọng
  lượng 8 cho cận dưới chiều 5, 5, 5, 6, 7, 7, 8 tại
  `n = 16, 20, 24, 28, 32, 40, 48` — tại `n=24` greedy thua construction
  tổng trực tiếp (5 so 6) vì construction dùng cả từ trọng lượng 16.
- **Mã ngẫu nhiên gần như không bao giờ triply even.** 0/20.000 cơ sở
  5 vector ngẫu nhiên trong `F2^16`, và 0/20.000 cơ sở toàn vector trọng
  lượng 8, đạt cả ba điều kiện.

## Chạy

```bash
python3 -m unittest discover -s tests   # 22 test
python3 -m benchmarks.bench             # 10 bảng, ~13 giây
```

## Cấu trúc

- `triplyeven/core.py` — tiêu chuẩn cơ sở, đối ngẫu/shorten/puncture,
  RM(1,m), Hamming [8,4], doubling, unital Hermitian trên `GF(p^2)`,
  tìm chiều tối đa exact/greedy, census maximality.
- `tests/test_triplyeven.py` — 22 test unittest.
- `benchmarks/bench.py` — 10 bảng số liệu ở trên.

## Giới hạn và hướng tiếp

- Chỉ abstract của arXiv:2612.40547 được đọc; chứng minh, tính maximal
  của `U_q^⊥` và shortening, và tính không tương đương doubling chưa
  được kiểm chứng. Maximality của `U_7^⊥` mới kiểm tra trên 2.107 block
  incidence vector, chưa phải mọi ứng viên.
- `q = 23` (trường hợp `7 mod 8` tiếp theo, độ dài 12.168) chưa dựng.
- Chiều tối đa exact mới tới `n = 12`; `n = 16` mới có maximality của
  RM(1,4) và cận dưới greedy, chưa chứng minh tối đa toàn cục bằng máy.
- Chưa tính weight enumerator đầy đủ của `U_7^⊥` (2^43 từ mã), mới lấy
  mẫu ngẫu nhiên và trọng lượng cơ sở.

## English summary

Exact, standard-library-only laboratory for triply even binary linear
codes (all weights divisible by 8), inspired by the abstract of
arXiv:2612.40547. The Hermitian unital is rebuilt from scratch over
GF(p^2): at q=7 the dual code is verified triply even [344,43] with
shortening [343,42], while q=3 and q=5 fail exactly as the abstract's
q ≡ 7 (mod 8) criterion predicts, even though the dimension formula
q^2-q+1 holds in all three cases. Also included: the three-condition
basis criterion (each condition shown load-bearing), RM(1,m) threshold
at m=4 with a maximality census for RM(1,4), an elementary doubling
construction, exact maximum dimensions at n=8,12, a maximal [24,6]
direct sum, and greedy lower bounds up to n=48.
