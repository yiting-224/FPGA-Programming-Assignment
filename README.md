# FPGA-Programming-Assignment
Topology-Aware Multi-FPGA  Partitioning

## 作業說明

Please turn in your program before 12/21 23:59.
The details of the assignment and the input files are attached.
Feel free to contact us if you have any problems.

Checker usage:
./checker <input_file> <output_file>

### 這個作業在做什麼

這是 CS 516000 的「多 FPGA 分割」作業。一個電路太大，一顆 FPGA 放不下，要拆到好幾顆 FPGA 上。你要寫一個程式 `partitioner`，決定每個電路節點放到哪一顆 FPGA。

目標是讓總連線成本（TLC）最小。節點之間有訊號線（hyperedge），訊號跨 FPGA 時要走 FPGA 之間的直接連線，每條連線有成本。所以放法會同時決定訊號能不能到達、以及花多少成本。

放法必須合法，三個條件缺一不可：

1. 每個節點剛好放在一顆 FPGA 上，不能複製。
2. 每顆 FPGA 的兩種節點數量都不能超過容量。
3. 每顆 FPGA 用到的 I/O 腳位不能超過上限。

非法的解在那筆測資得 0 分。分數的算法是：成績 80% 看 TLC 在全班的排名（最好 100 分，最差合法解 70 分），20% 看報告和程式完整度。

### checker 是什麼

`checker` 是助教給的驗證程式，用法是：

./checker <輸入檔> <你的輸出檔>

它會檢查你的輸出合法不合法，合法的話算出 TLC。

輸出長這樣：

`Legal : YES` 或 `NO`（NO 時會列出違規原因，例如兩顆 FPGA 之間沒有連線卻要傳訊號）

`TLC   : 數字`

它的作用是讓你在繳交前確認程式不會得 0 分，也能比較不同版本的好壞。助教的評分應該用同一套標準。

#### 目前進度：程式和報告都做完了，5 筆公開測資都是合法的。繳交檔是 115062556.zip，期限 12/21 23:59
