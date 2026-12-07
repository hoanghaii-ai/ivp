# Giải hệ bài toán giá trị ban đầu (IVP) – Mục 7.6, Tính toán khoa học (Nhóm 13)

Code minh họa cho bài thuyết trình: RK4 dạng vector, Velocity Verlet và bảo toàn năng lượng,
cùng các test case đời sống (dịch cúm, con lắc, đồng hồ quả lắc, quỹ đạo Trái Đất).

## Cài đặt và chạy
```bash
pip install -r requirements.txt
pytest -q                                   # 11 test, kiểm tra cả các con số trong slide
python examples/01_sir_dich_cum_truong_noi_tru.py
python examples/02_con_lac_rk4_vs_verlet.py
python examples/03_dong_ho_con_lac_sai_so_pha.py
python examples/04_quy_dao_trai_dat.py
```
Hình được lưu vào `figures/`.

## Cấu trúc
| Đường dẫn | Nội dung | Slide |
|---|---|---|
| `ivp/integrators.py` | `rk4_step`, `integrate_rk4`, `velocity_verlet_step`, `integrate_verlet` | 4, 8 |
| `ivp/models.py` | SIR, con lắc, Hamiltonian, lực hấp dẫn | 2, 3, 5, 10 |
| `examples/01_*` | SIR, 3 tình huống | 2, 4 |
| `examples/02_*` | Con lắc: RK4 so với Verlet, k = 0.5, t đến 10 000 | 5–12 |
| `examples/03_*` | Đồng hồ quả lắc, sai số pha | 12 |
| `examples/04_*` | Quỹ đạo Trái Đất, năng lượng | 9–11 |
| `tests/` | Test tự động | tất cả |
| `docs/ung_dung_doi_song.md` | Ứng dụng đời sống và câu hỏi dự kiến | kết luận |
| `docs/huong_dan_github.md` | Đưa lên GitHub, dùng Claude | – |

## Kết quả chính (đã chạy thật)
| Đại lượng | RK4 | Velocity Verlet |
|---|---|---|
| Biên độ con lắc gần t = 10 000 | ≈ 0.106 rad | 0.785 rad |
| Năng lượng H (đúng: 0.2929) | 0.2929 → 0.0056 | trong [0.275; 0.293] |
| Chu kỳ (đúng: 6.534) | – | 6.471 (lệch −0.98%) |
| Quỹ đạo Trái Đất, bước 10 ngày, 1000 năm | năng lượng trôi ~3% | dao động ≤ 7e-4 |
| Quỹ đạo Trái Đất, bước 1 ngày, 100 năm | ΔE/E0 ~ 3e-8 (tốt hơn) | ~5e-6 |
