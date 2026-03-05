# OFDM-Channel-Equalization

## 🇬🇧 English

A MATLAB simulation of an OFDM system with channel estimation and equalization techniques, developed as a course project in the Signal Processing / Digital Communications curriculum at Ho Chi Minh City University of Science.

### Overview

This project designs and simulates **ZF (Zero Forcing)** and **MMSE (Minimum Mean Square Error)** equalizers for an OFDM system operating over a multipath fading channel, combined with two channel estimation methods: **LS (Least Squares)** and **DFT-based estimation**.

### System Parameters
- FFT size: N = 64 subcarriers (48 data + 4 pilots + 12 zero-padded)
- Cyclic Prefix (CP): N/4 = 16 samples
- Modulation: QPSK
- Data rate: 10 Mbps
- Pilot positions: indices [12, 26, 40, 54] (uniformly spaced)
- Multipath channel: 3-tap with delays [0, 0.05, 0.1] µs

### Features
- QPSK modulation/demodulation
- OFDM frame construction with pilot insertion, IFFT, and cyclic prefix
- Realistic multipath fading channel simulation
- Channel estimation: LS (interpolated) and DFT-based (noise-reduced)
- Per-subcarrier equalization: ZF and MMSE
- BER comparison across 4 configurations: ZF+LS, MMSE+LS, ZF+DFT, MMSE+DFT
- BER benchmarked against AWGN and theoretical fading curves
- Coherence bandwidth analysis vs. pilot spacing

### Files
| File | Description |
|---|---|
| `final.m` | Main simulation script |
| `a__Modulation_QPSK.m` | QPSK modulator |
| `a__Demodulation_QPSK.m` | QPSK demodulator |
| `iif.m` | Ternary helper function |

### Technologies
- MATLAB (Signal Processing Toolbox, Communications Toolbox)

### Authors
- Lê Thanh Vy – 22207107
- Lê Trần Anh Kiệt – 22207116
- Lê Hoàng Bảo Ngọc – 22207119

**Course:** Signal Processing / Digital Communications — HCMUS  
**Group:** Nhóm 5

---

## 🇻🇳 Tiếng Việt

Mô phỏng hệ thống OFDM tích hợp ước lượng kênh và cân bằng kênh bằng MATLAB, thực hiện trong khuôn khổ đồ án môn học tại Trường Đại học Khoa học Tự nhiên – ĐHQG TP.HCM.

### Tổng quan

Đồ án thiết kế và mô phỏng **bộ cân bằng ZF (Zero Forcing)** và **MMSE (Minimum Mean Square Error)** cho hệ thống OFDM truyền qua kênh đa đường, kết hợp hai phương pháp ước lượng kênh: **LS (Least Squares)** và **ước lượng dựa trên DFT**.

### Tham số hệ thống
- Kích thước FFT: N = 64 (48 sóng mang dữ liệu + 4 pilot + 12 zero padding)
- Tiền tố vòng (CP): N/4 = 16 mẫu
- Điều chế: QPSK
- Tốc độ dữ liệu: 10 Mbps
- Vị trí pilot: [12, 26, 40, 54] (phân bố đều)
- Kênh đa đường: 3 tap, trễ [0, 0.05, 0.1] µs

### Tính năng
- Điều chế/giải điều chế QPSK
- Xây dựng khung OFDM: chèn pilot, IFFT, thêm CP
- Mô phỏng kênh fading đa đường thực tế
- Ước lượng kênh: LS (nội suy) và DFT (giảm nhiễu)
- Cân bằng per-subcarrier: ZF và MMSE
- So sánh BER của 4 cấu hình: ZF+LS, MMSE+LS, ZF+DFT, MMSE+DFT
- Đối chiếu BER với AWGN lý thuyết và mô hình fading
- Phân tích coherence bandwidth so với khoảng cách pilot

### Các file
| File | Mô tả |
|---|---|
| `final.m` | Script mô phỏng chính |
| `a__Modulation_QPSK.m` | Bộ điều chế QPSK |
| `a__Demodulation_QPSK.m` | Bộ giải điều chế QPSK |
| `iif.m` | Hàm hỗ trợ điều kiện 3 ngôi |

### Công nghệ
- MATLAB (Signal Processing Toolbox, Communications Toolbox)

### Thành viên nhóm
- Lê Thanh Vy – 22207107
- Lê Trần Anh Kiệt – 22207116
- Lê Hoàng Bảo Ngọc – 22207119

**Môn học:** Xử lý tín hiệu / Thông tin số — ĐHKHTN TP.HCM  
**Nhóm:** Nhóm 5
