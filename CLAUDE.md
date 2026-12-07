# Hướng dẫn cho Claude khi làm việc trong repo này

## Bối cảnh
Repo phục vụ bài thuyết trình môn **Tính toán khoa học**, chương 7, mục 7.6 *Giải hệ IVP*
(Nhóm 13, ĐH Bách khoa Hà Nội). Slide có 2 phần: (1) viết bài toán thành hệ IVP và giải bằng RK4
dạng vector (SIR, con lắc); (2) Velocity Verlet và vấn đề bảo toàn năng lượng.

## Lệnh thường dùng
- Test: `pytest -q`
- Ví dụ: `python examples/0N_*.py` (hình lưu vào `figures/`)

## Quy ước
- Trả lời, comment và docstring bằng **tiếng Việt**; tên hàm/biến bằng tiếng Anh.
- Ký hiệu theo slide: `k` là bước thời gian, `y` là vector nghiệm (mảng NumPy), `alpha = g/l`.
- Mỗi lần sửa thuật toán phải chạy `pytest -q`. Các test khẳng định các số trong slide
  (biên độ RK4 ≈ 0.11, H: 0.2929 → 0.0056, Verlet H ∈ [0.275; 0.293], chu kỳ 6.47 so với 6.53).
- Không làm đẹp kết quả: nếu một thí nghiệm cho thấy RK4 tốt hơn Verlet ở chế độ nào đó
  (ví dụ 4, bước nhỏ), phải ghi rõ. Số liệu giả định phải ghi “giả định”.
- Số liệu thực tế (tham số SIR trường nội trú…) cần ghi nguồn hoặc nhắc đối chiếu nguồn.

## Khi được nhờ hỗ trợ thuyết trình
- Giải thích ngắn gọn, đúng thời lượng lời thoại (~45–70 giây mỗi slide).
- Gợi ý hình từ `figures/` để thay hình trong slide, nêu rõ slide nào.
- Chuẩn bị câu hỏi phản biện (xem `docs/ung_dung_doi_song.md`).
