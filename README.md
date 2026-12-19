# interlace-lab

Mô phỏng chính xác (exact, không lấy mẫu cho các bảng liệt kê) của bài báo
**"A proof of the Arratia-Bollobás-Sorkin conjecture on the interlace
polynomial"** (Dongxu Li, Qi Yan, arXiv:2612.28130, nộp 17/12/2026):
https://arxiv.org/abs/2612.28130

## Bài toán

Với đồ thị đơn `G` có `n` đỉnh, ma trận kề `A` trên trường hai phần tử
`GF(2)`, giá trị `q_G(1)` của đa thức interlace đếm số ma trận con chính
không suy biến của `A` (ma trận rỗng tính là không suy biến), và
`p(G) = q_G(1)/2^n`. Arratia, Bollobás và Sorkin (2004) phỏng đoán các giá
trị lớn nhất của `p(G)` ổn định thành một dãy hằng số. Bài báo chứng minh
mọi giá trị trên `1/3` đúng bằng

```
p(G) = (1 + 2^-r)/3,   r lẻ, 1 <= r <= n,   r = rank(I + A),
```

nên `c_k = (1 + 2^-(2k-1))/3` và ngưỡng ổn định sắc cho `k` giá trị lớn
nhất là `n = 2k-1`; mọi giá trị đều đạt bởi một circle graph. Sâu hơn, với
số Jacobsthal `J_r = (2^r - (-1)^r)/3`: `2^r p(G) = J_r` khi
`deg q_G <= 2`, và `2^r p(G) <= J_r - 1` khi `deg q_G >= 3`. Chứng minh
viết `2^r p(G)` thành trung bình trên các đồ thị bậc chẵn `H_y` của số
diagonal completion không suy biến `N(H_y)`; chu trình `C_s` là đồ thị
chẵn duy nhất cực đại hoá `N(H) = J_s` (`s >= 3`), và việc ghép cặp các
số hạng cho khoảng trống nguyên `1` ở trên. Giá trị lớn nhất dưới `2^n/3`
là `floor(2^n/3)`.

Repo này cài: liệt kê toàn bộ đồ thị có nhãn `n <= 6` và đồ thị chẵn
`s <= 7` bằng mặt nạ bit GF(2); phân phối nullity của mọi ma trận con
chính và hệ số đa thức `q_G(x)`; phân tích trung bình Lemma 6
(`D = L^T B L`, các đồ thị `H_y`, loại cột của `V`); xây dựng circle graph
của bài báo và phép thay đỉnh bằng clique; đếm mạch Euler của đồ thị có
hướng indegree=outdegree=2; hill-climbing lật cạnh và độ nhạy lật một
cạnh. Chỉ dùng thư viện chuẩn Python.

## Chạy

```bash
python3 -m unittest discover -s tests -v            # 24 test, ~5 giây
PYTHONPATH=. python3 benchmarks/bench_interlace.py  # 15 bảng, ~140 giây
```

## Phát hiện chính (đo được)

- **Phổ trên 1/3 khớp tuyệt đối, và rất thưa.** Liệt kê mọi đồ thị có nhãn
  `n <= 6`: các giá trị `q_G(1)` trên `2^n/3` đúng là
  `(2^n + 2^(n-r))/3` với `r` lẻ (n=6: chỉ 22, 24, 32 — không có
  23, 25..31), nhưng tỉ lệ đồ thị đạt được tụt nhanh: 50% (n=3),
  29,7% (n=4), 20,3% (n=5), 7,3% (n=6). Giá trị lớn nhất dưới ngưỡng là
  đúng `floor(2^n/3)` và chỉ đạt khi `deg <= 2`, `r = 2*floor(n/2)`
  (n=6: q=21, 1.260 đồ thị), nên khoảng trống quanh `1/3` là hai phía.
- **`deg q_G <= 2` khoá cứng giá trị.** Ở n=6, mọi đồ thị với `deg <= 2`
  (4.649 đồ thị) có deficit `J_r - 2^r p(G)` đúng bằng 0 — `q` xác định
  duy nhất bởi `r`, không phụ thuộc cấu trúc còn lại. Khi `deg >= 3`,
  deficit tối thiểu đúng bằng 1 (4.100 đồ thị chạm), và mỗi bậc tăng thêm
  hạ trần rõ rệt: ở r=6, max `2^r p` là 21/19/13/5/1 cho deg 2/3/4/5/6.
- **Chu trình là cực đại duy nhất, khoảng cách đúng 2.** Liệt kê mọi đồ
  thị chẵn `s <= 7` (32.768 đồ thị ở s=7): `N(H)` luôn lẻ, max `= J_s`
  đạt đúng `(s-1)!/2` lần (các chu trình có nhãn), giá trị thứ hai đúng
  `J_s - 2`. Điều kiện chẵn là thiết yếu: sao `K_{1,3}` không chẵn có
  `N = 7 > J_4 = 5`, và đường `P_s` có `N(P_s) = J_{s+1}`. Phân phối của
  chu trình khớp công thức `F_{C_s}(t) = J_s + 2^(s-1) t + J_(s-1) t^2`
  tới s=12.
- **Ngoại lệ hạng 5 đo được.** Trong 2.112 đồ thị n=6 đạt q=22 (r=5),
  1.980 đồ thị có 5 lân cận đóng phân biệt (thay đỉnh bằng clique từ đồ
  thị 5 đỉnh) nhưng 132 đồ thị có 6 — đúng họ bánh xe W6
  (`q = 12x + 10x^2`) mà bài báo chỉ ra không rút gọn được. Đặc trưng
  Proposition 10 (B^-1 bỏ đường chéo là chu trình + cột V đơn vị, trừ cột
  toàn 1 khi r=5) khớp 396/396 đồ thị ngẫu nhiên kiểm tra, và tỉ lệ
  `H_y` dưới `J_r` có min đúng 0,500 — cận ghép cặp là sắc — nhưng trung
  bình 0,997: gần như mọi số hạng đều dưới max.
- **Đồ thị điển hình ở xa vùng cực trị.** `E[p(G)]` trên đồ thị đều có
  dạng đóng (xác suất ma trận alternating ngẫu nhiên không suy biến) và
  tiến về ~0,2097, xa dưới 1/3; đồ thị ngẫu nhiên cạnh-p=0,5 ở n=16 có
  mean 0,211, max 0,239 trong 120 mẫu, 0% trên 1/3. Petersen có
  p = 216/1024 = 0,211 — đúng mức điển hình. Ngược lại hill-climbing lật
  cạnh từ điểm ngẫu nhiên *đậu đúng lên phổ*: n=7 đạt 3/8, n=8..10 đạt
  11/32, nhưng không bao giờ tới `K_n` (1/2) và ở n=11 kẹt ở
  161/512 < 1/3.
- **Cực trị mong manh theo cách có cấu trúc.** Lật một cạnh của W6 luôn
  rơi xuống dưới ngưỡng (q tối đa sau lật là 21 = floor(64/3), 0/15 lần
  giữ được trên 1/3); lật một cạnh của `K_10` luôn cho đúng q=384,
  p=3/8 = c_2; lật cạnh của circle graph G9 có thể *tăng* q từ 171 lên
  172 — nhảy lên giá trị phổ r=7 — và 7/36 lần lật vẫn trên 1/3.
- **Mạch Euler khớp từng số.** Đếm cặp ghép incoming/outgoing cho đồ thị
  có hướng đọc từ từ hai lần xuất hiện: bằng đúng `q_G(1)` của interlace
  graph trong 60/60 từ ngẫu nhiên, và từ circulant của bài báo cho đúng
  `J_r` mạch Euler (r=3..11). Đường P_n có q là số Fibonacci, sao có
  q = n, chu trình C_n chỉ cực trị ở n=5 (deg phình theo n).

## English summary

Exact simulation of Li–Yan's proof of the Arratia–Bollobás–Sorkin
conjecture (arXiv:2612.28130): the values of `p(G) = q_G(1)/2^n` above
`1/3` are exactly `(1+2^-r)/3` for odd `r = rank(I+A)`. Exhaustive
enumeration of labelled graphs (n<=6) and even graphs (s<=7) over GF(2)
bitmasks reproduces the spectrum, the `J_r` vs `J_r-1` gap by
`deg q_G`, the unique cycle maximiser of diagonal completions, the
rank-5 wheel exception (132 of 2112 extremal graphs at n=6), the
averaging identity and pairing bound, circle-graph constructions,
Euler-circuit counts, and the sharp stabilisation threshold `n=2k-1`.
Typical graphs sit far below the extremal regime (`E[p] -> 0.2097`),
while edge-flip hill climbing lands exactly on spectrum values.
Standard library only; 24 tests, 15 benchmark tables.
