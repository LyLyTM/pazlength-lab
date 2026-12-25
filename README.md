# pazlength-lab

**Độ dài Paz `ell(S)` của tập sinh đại số ma trận** — phòng thí nghiệm
**exact** trên trường hữu hạn, thư viện chuẩn Python thuần.

> English summary: exact laboratory on Paz's length conjecture
> (Vorotnikov–Glebskii–Shipova–Afanasev, arXiv:2612.41381, abstract
> only). `ell(S)` is the least `k` such that products of at most `k`
> elements of `S`, including the empty product, span `M_n(F)`; the
> abstract reports `ell(S) <= (3/sqrt(2))n - 2` in general and the
> sharp `ell(S) <= 2n - 2` for `n <= 33` and odd `n <= 43`. This lab
> computes word-space dimension profiles exactly over `F_p` by
> incremental Gaussian elimination. Findings: at `n = 2` every
> generating pair over `F_2, F_3, F_5` (census) has `ell = 2` and
> profile `(1, 3, 4)`, and the generating-pair count matches a closed
> formula in `p` (96, 3888, 300000; formula also matches an `F_7`
> census in exploration). At `n = 3` over `F_2` (262,144 ordered
> pairs) only two profiles occur among generating pairs:
> `(1, 3, 7, 9)` with `ell = 3` (91,392 pairs) and `(1, 3, 6, 8, 9)`
> with `ell = 4 = 2n - 2` (37,632); `ell = 3` forces both generators
> to have minimal-polynomial degree 3 and rank at least 2, and any
> generating pair with a generator of degree `< 3` has `ell = 4`.
> The extremal family cyclic-shift + `E_11` attains `ell = 2n - 2`
> for `n = 3..10` over `F_2, F_3, F_5` with triangular growth
> increments `2, 3, ..., n, ..., 2, 1`, while diagonal + shift grows
> quadratically (`dim W_k = 1 + k(k+1)`, `ell = n`) when `p > n` but
> slows to the extremal profile when `p = n = 5` (`ell = 8`). Random
> pairs grow by doubling (`1, 3, 7, 15, 31, ...`) and have logarithmic
> length. Affine shifts `A -> A + I` and transposition preserve `ell`
> on the whole `n = 3` census; dropping the empty product rarely
> raises it. The same integer pair can have different lengths over
> different fields.

## Nguồn cảm hứng và phạm vi

Bài báo: *A Linear Upper Bound in Paz's Length Conjecture* (Igor
Vorotnikov, Nikita Glebskii, Alina Shipova, Igor Afanasev,
arXiv:2612.41381, nộp 24/12/2026). Lab này **chỉ đọc abstract**, không
đọc toàn văn và không chạy mã Lean đi kèm. Abstract định nghĩa độ dài
`ell(S)`, khẳng định cận `ell(S) <= (3/sqrt(2))n - 2` cho trường bất
kỳ, cận sắc `ell(S) <= 2n - 2` khi `n <= 33` hoặc `n` lẻ `<= 43`, và
nói ba cận đã được kiểm chứng bằng Lean 4 (khẳng định của tác giả;
lab không tái lập chứng minh, normal words hay hai construction của
bài báo — cần toàn văn). Lab tự tính exact trên `F_p` với `n` nhỏ:
census đầy đủ cặp sinh ở `n = 2` (`p = 2, 3, 5`) và `n = 3` (`F_2`),
họ cấu trúc tới `n = 10`, cặp ngẫu nhiên có seed tới `n = 8`.

Định nghĩa dùng trong lab: `W_k = span{các từ độ dài <= k}` (kể cả từ
rỗng = ma trận đơn vị), hồ sơ tăng trưởng là dãy `dim W_k`, và
`ell(S)` là `k` đầu tiên với `dim W_k = n^2` (không tồn tại nếu `S`
không sinh). Tính exact bằng khử Gauss tăng dần: chỉ nhân các vector
cơ sở mới thêm ở lớp `k` với phần tử sinh, vì
`W_{k+1} = W_k + W_k S` và `W_k = W_{k-1} + span(phần mới)`.

## Phát hiện chính

1. **n = 2: mọi cặp sinh đều cực trị và cùng một hồ sơ.** Census cặp
   có thứ tự trên `F_2/F_3/F_5`: số cặp sinh `96/256`, `3.888/6.561`,
   `300.000/390.625`, tất cả có `ell = 2 = 2n - 2` và hồ sơ
   `(1, 3, 4)`. Số cặp sinh khớp công thức đóng theo `p` (đếm qua đại
   số con cực đại Borel/trường bậc hai, xem docstring trong
   `pazlength/core.py`; census kiểm chứng `p <= 5`, và một census
   `F_7` lúc khám phá cho `4.840.416` cũng khớp công thức).
2. **n = 3 trên F_2 chỉ có hai hồ sơ.** Trong 262.144 cặp có thứ tự:
   91.392 cặp sinh với `ell = 3`, hồ sơ `(1, 3, 7, 9)`; 37.632 cặp
   sinh với `ell = 4 = 2n - 2`, hồ sơ `(1, 3, 6, 8, 9)`; còn lại
   không sinh. Không cặp sinh nào có `dim W_1 < 3`: hai phần tử sinh
   cùng đơn vị luôn độc lập tuyến tính khi cặp sinh được.
3. **Bậc đa thức tối tiểu quyết định phía chậm.** Ở census trên,
   `ell = 3` kéo theo cả hai phần tử sinh có bậc đa thức tối tiểu
   đúng 3 và hạng ít nhất 2; ngược lại mọi cặp sinh mà một phần tử có
   bậc `< 3` đều có `ell = 4` (21.504 cặp), nhưng bậc `(3, 3)` vẫn
   có thể chậm (16.128 cặp `ell = 4`). Phần tử sinh hạng 1 luôn nằm
   ở phía cực trị.
4. **Họ cực trị mọi thang đo: shift vòng + `E_11`.** Với `n = 3..10`
   trên `F_2, F_3, F_5`, `ell = 2n - 2` đúng cận sắc, và bước tăng
   chiều là tam giác `2, 3, ..., n, n-1, ..., 2, 1` (ví dụ `n = 8`:
   dims `1, 3, 6, 10, 15, 21, 28, 36, 43, 49, 54, 58, 61, 63, 64`).
   Đây là tăng trưởng chậm nhất có thể theo nghĩa mỗi lớp chỉ thêm
   đúng số chiều của họ này; đơn vị ma trận `E_{n,1}` cần từ dài nhất.
5. **Chéo + shift tăng bậc hai, nhưng cỡ trường chịu lực.** Khi
   `p > n` và các phần tử chéo phân biệt, `dim W_k = 1 + k(k+1)` với
   `k < n` và `ell = n` (kiểm `n = 4..9`). Nhưng cùng cặp nguyên
   `n = 5` trên `F_5` sụp về hồ sơ cực trị `(1, 3, 6, 10, 15, 19, 22,
   24, 25)`, `ell = 8`, trong khi trên `F_7` là `ell = 5`: quan hệ
   `a^5 = a` trên `F_5` giết mất tăng trưởng bậc hai.
6. **Cặp ngẫu nhiên tăng gấp đôi, độ dài logarit.** Mẫu seed cố định
   300 cặp: hồ sơ phổ biến nhất là `1, 3, 7, 15, 31, ...` (mỗi lớp
   gần như nhân đôi, chạm trần `n^2`), `ell` điển hình bằng cận đếm
   từ `2^{k+1} - 1 >= n^2` (n = 8, F_2: 289/300 cặp sinh, tất cả
   `ell = 6`). Cực trị tuyến tính `2n - 2` và điển hình logarit cách
   nhau rất xa.
7. **Một phần tử sinh không bao giờ đủ; ba phần tử rút ngắn mạnh.**
   Census `n = 3, F_2`: chiều cuối của một phần tử sinh là bậc đa
   thức tối tiểu (`1: 2, 2: 98, 3: 412` ma trận). Bộ ba ở `n = 2,
   F_2` (census 4.096): `ell = 1` có 1.344, `ell = 2` có 1.344.
   Mẫu bộ ba `n = 3, F_2`: `ell = 2` chiếm 1.360/2.000.
8. **Bất biến và ablation.** Dịch affine `A -> A + I` giữ nguyên mọi
   không gian từ (từ theo `A + I` khai triển thành từ theo `A` cùng
   độ dài và ngược lại) và chuyển vị cả hai phần tử sinh giữ nguyên
   `ell` (đảo ngược từ): cả hai đúng trên toàn census `n = 3, F_2`
   không ngoại lệ. Bỏ từ rỗng khỏi định nghĩa hiếm khi làm tăng độ
   dài (mẫu 3.000 cặp: 7 ca tăng `3 -> 4`, còn lại giữ nguyên) — từ
   rỗng gần như không chịu lực ở cỡ này, nhưng vẫn cần cho định
   nghĩa đúng khi đơn vị không nằm trong span các từ dương.
9. **Độ dài phụ thuộc trường.** Cùng một cặp ma trận nguyên `n = 3`
   có thể có `ell` khác nhau trên `F_2/F_3/F_5`, kể cả sinh được ở
   trường này mà không sinh ở trường kia (ví dụ trong benchmark bảng
   10: `[None, 4, 4]` và `[3, 4, 3]`).

## Chạy

```bash
python3 -m unittest discover -s tests -v   # 16 test, ~21 giây
python3 -m benchmarks.bench                # 10 bảng, ~34 giây
```

Thư viện chuẩn thuần, không phụ thuộc ngoài. Census `n = 3` trên
`F_3` (19.683 ma trận, ~3,9×10^8 cặp) và `n = 4` trên `F_2` chưa
làm exact trong bản này; hướng tiếp theo là census theo đại diện lớp
liên hợp có trọng số, đọc toàn văn đối chiếu normal words/construction
của bài báo, và phân loại cặp cực trị `ell = 2n - 2` ở `n = 4`.

## Giấy phép

MIT — xem `LICENSE`.
