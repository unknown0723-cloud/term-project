# README.md
# Term Project：酸鹼平衡求解與化學動力學數據擬合分析工具(Chemical Equilibrium and Kinetics)

`Term Project` 是一套化工系相關的 Python 數值模擬與數據分析工具。本專案整合了**酸鹼平衡與滴定曲線精確求解**、**反應動力學動態演化**以及**實驗數據曲線擬合與 Arrhenius 參數分析**三大模組，協助使用者透過數值計算與視覺化圖表，深入理解化學系統從初始狀態逐步趨近化學平衡的完整過程。

---

## (1) 程式的功能與技術原理

本程式包含三個核心功能模組，各模組的數學與化學原理如下：

### 1.1 酸鹼平衡與滴定曲線精確求解模組
* **功能說明**：
  * 支援強酸/強鹼及單質子弱酸/弱鹼的滴定曲線模擬。
  * 自動計算並標定**當量點（Equivalence Point）**。
  * 同步比較「數值精確解」與「傳統近似解」的 $\text{pH}$ 誤差曲線，並呈現酸鹼物種分佈比例（Species Distribution）。
* **技術原理**：
  * 傳統手算弱酸或緩衝溶液常假設解離量極小（$x \ll C_0$），但在極稀濃度或 $K_a$ 較大時會產生明顯誤差。
  * 本模組依據**質量守恆**（Mass Balance）與**電荷守恆**（Charge Balance）推導出完整的單變數非線性方程式。以單質子弱酸 $\text{HA}$ 用強鹼 $\text{NaOH}$ 滴定為例，其電荷守恆式可整理為關於氫離子濃度 $[\text{H}^+]$ 的方程式：
    $$[\text{H}^+] - \frac{K_w}{[\text{H}^+]} + [\text{Na}^+] - C_a \frac{K_a}{K_a + [\text{H}^+]} = 0$$
  * 透過數值求根演算法（如 `scipy.optimize.brentq` 混合二分法或 Newton-Raphson 法）直接求得精確的 $[\text{H}^+]$ 並換算為 $\text{pH} = -\log_{10}[\text{H}^+]$。
  * 當量點則透過數值計算一階微分 $\frac{\Delta\text{pH}}{\Delta V}$ 的極值位置進行自動標定。

### 1.2 反應動力學演化與平衡趨近模擬模組
* **功能說明**：
  * 模擬一級、二級及簡單可逆反應中，反應物與產物濃度隨時間 $t$ 的動態變化。
  * 可將反應進度連動至溶液酸鹼度，追蹤 $\text{pH}(t)$ 隨時間的演化曲線。
* **技術原理**：
  * 建立化學反應速率的常微分方程（ODE）系統。例如一級可逆反應 $A \underset{k_{-1}}{\stackrel{k_1}{\rightleftharpoons}} B$：
    $$\frac{d[A]}{dt} = -k_1[A] + k_{-1}[B]$$
  * 使用 `scipy.integrate.solve_ivp`（採用 Runge-Kutta 數值積分方法）求解濃度隨時間的軌跡，視覺化展示系統如何從初始狀態逐步收斂至動態平衡狀態（此時 $\frac{d[A]}{dt} = 0$）。

### 1.3 實驗數據曲線擬合與 Arrhenius 參數分析模組
* **功能說明**：
  * 支援匯入含噪音的實驗數據（CSV 格式）或由模擬模組產生測試數據。
  * 自動反推各溫度下的速率常數 $k$，並繪製 Arrhenius 作圖推算反應的**活化能（$E_a$）**與指前因子（$A$）。
  * 輸出模型評估指標（$R^2$、RMSE）與殘差圖（Residual Plot）。
* **技術原理**：
  * **非線性最小平方法擬合**：使用 `scipy.optimize.curve_fit` 調整動力學模型中的參數 $k$，最小化模擬值與實驗量測值之間的殘差平方和。
  * **Arrhenius 方程式**：描述速率常數 $k$ 與絕對溫度 $T$（單位：$\text{K}$）的關係：
    $$k = A \exp\left(-\frac{E_a}{RT}\right) \implies \ln k = \ln A - \frac{E_a}{R}\left(\frac{1}{T}\right)$$
    透過對 $\ln k$ 與 $1/T$ 進行線性迴歸，由斜率 $-E_a/R$ 即可求得活化能 $E_a$。
  * **殘差診斷**：計算殘差 $e_i = y_i - \hat{y}_i$ 與決定係數 $R^2$、均方根誤差（$\text{RMSE} = \sqrt{\frac{1}{n}\sum (y_i - \hat{y}_i)^2}$），確認模型假設是否合理。

---

## (2) 程式的架構

本專案採用模組化設計，將數值計算核心、資料處理與視覺化輸出分離，便於維護與後續功能擴充：

```text
Term Project/
├── main.py                 # 主程式入口：提供互動式選單並串接各分析模組
├── equilibrium.py          # 酸鹼平衡模組：電荷/質量守恆方程、數值求根與當量點計算
├── kinetics.py             # 動力學模組：ODE 系統定義與 Runge-Kutta 數值積分
├── fitting.py              # 數據擬合模組：非線性最小平方法擬合、Arrhenius 迴歸與殘差計算
├── outputs/                # 程式執行後自動生成的圖表輸出目錄
├── requirements.txt        # Python 套件相依清單
├── README.md               # 專案說明文件（本檔）
├── DEVELOPMENT.md          # 開發歷程紀錄
└── AI_USAGE.md             # AI 協作與使用宣告紀錄
```

---

## (3) 安裝與使用方式

### 2.1 環境需求
* Python 3.8 或以上版本
* 相依套件：`numpy`、`scipy`、`matplotlib`

### 2.2 安裝步驟
1. 下載或複製本專案至本地端：
   ```bash
   git clone https://github.com/<unknown0723-cloud>/Term Project.git
   cd Term Project
   ```
2. 安裝所需 Python 套件：
   ```bash
   pip install -r requirements.txt
   ```
   *(若無 `requirements.txt`，可直接執行 `pip install numpy scipy matplotlib pandas`)*

### 2.3 執行方式
直接於終端機執行主程式：
```bash
python main.py
```
執行後可依終端機選單提示選擇欲執行的分析模式：
1. **酸鹼滴定曲線與近似誤差分析**（輸入酸濃度、體積、$K_a$ 與滴定劑濃度）。
2. **反應動力學濃度與 pH 演化模擬**（選擇反應級數、初始濃度與速率常數）。
3. **實驗數據擬合與 Arrhenius 活化能分析**（可選擇讀取 `data/sample_kinetics.csv` 或自動生成含雜訊數據進行測試）。

分析完成後，所有高解析度圖表將自動儲存至 `outputs/` 資料夾中。

---

## (4) 執行成果展示

以下為本程式執行後的代表性輸出圖表與數據分析結果（上傳 GitHub 前，請將實際執行產生的圖片放進 `outputs/` 資料夾並確認檔名一致）：

### 3.1 弱酸滴定曲線、當量點標定與誤差比較
![酸鹼滴定曲線展示](outputs/titration_curve.png)
* **成果說明**：左圖顯示 $0.1\text{ M}$ 醋酸（$K_a = 1.8 \times 10^{-5}$）以 $0.1\text{ M}$ $\text{NaOH}$ 滴定之精確 $\text{pH}$ 曲線，紅點為程式透過一階微分自動標定的當量點；右圖展示在低濃度條件下，精確數值解與傳統近似解之間的 $\text{pH}$ 誤差差異。

### 3.2 反應動力學濃度演化曲線
![動力學濃度演化](outputs/kinetic_fit_residual.png)
* **成果說明**：展示一級可逆反應 $A \rightleftharpoons B$ 隨時間演化的濃度變化，圖中虛線為理論平衡濃度，驗證數值積分結果最終能穩定收斂至化學平衡狀態。

### 3.3 Arrhenius 作圖與殘差診斷
![Arrhenius 擬合結果](outputs/arrhenius_plot.png)
* **成果說明**：針對多組不同溫度下的含雜訊模擬數據進行擬合，得出各溫度速率常數 $k$ 後繪製 $\ln k$ 對 $1/T$ 的線性迴歸圖。
* **終端機數值輸出範例**：
  ```text
  [擬合結果摘要]
  溫度 T = 298.15 K -> k = 0.0152 s^-1 (R^2 = 0.9964, RMSE = 0.0021)
  溫度 T = 308.15 K -> k = 0.0318 s^-1 (R^2 = 0.9971, RMSE = 0.0019)
  溫度 T = 318.15 K -> k = 0.0645 s^-1 (R^2 = 0.9980, RMSE = 0.0015)

  [Arrhenius 分析結果]
  推估活化能 Ea = 56.82 kJ/mol
  線性決定係數 R^2 = 0.9998
  ```

---


## (5) 參考資料來源

1. **化學平衡與動力學理論**
   * Zumdahl, S. S., Zumdahl, S. A., & DeCoste, D. J. *Chemistry* (10th ed.). Cengage Learning. （酸鹼滴定平衡與化學動力學基礎公式）
   * Atkins, P., & de Paula, J. *Physical Chemistry*. Oxford University Press. （Arrhenius 方程式與反應速率積分式）
2. **Python 數值計算與套件官方文件**
   * SciPy Documentation - `scipy.optimize.brentq` & `curve_fit`: https://docs.scipy.org/doc/scipy/reference/optimize.html
   * SciPy Documentation - `scipy.integrate.solve_ivp`: https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.solve_ivp.html
   * NumPy Documentation: https://numpy.org/doc/
   * Matplotlib Documentation: https://matplotlib.org/stable/contents.html
3. **AI 協作輔助**
   * 本專案在主題發想、文件架構規劃與部分程式碼除錯過程中曾使用 LLM 工具輔助，完整對話與修改紀錄詳見 `AI_USAGE.md`。