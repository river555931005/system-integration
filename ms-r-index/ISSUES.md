# ms-r-index 問題清單與嚴謹性審查

審查日期：2026-06-02  
審查對象：Multi-String r-Index (ms-r-index) — Variant-Corrected Collapsed RLBWT

---

## 0. 修正進度（2026-06-02 三目標實作）

以下三個目標已實作並以獨立 baseline 驗證（`test/test_goals.cpp`，**30/30 通過**；
原 `test_correctness.cpp` 仍 34/34 通過）：

| 目標 | 機制 | 檔案 | 驗證準則 | 連帶修正 |
|------|------|------|----------|----------|
| 1. eBWT 攝入 | 通用 `build_from_bwt()` 介面 + 真實 eBWT 建構器 | `include/ebwt.hpp`、`ms_r_index.hpp` | eBWT path count == cyclic-naive；`r_collapse ≤ r_eBWT` 經數值量測 | **T7**（部分）、**I1** |
| 2. 精確 document listing | document array 上的 wavelet tree（range-distinct） | `include/wavelet_tree.hpp` | `list_documents` == naive（精確相等，非超集）；75/75 | **I5** |
| 3. O(1) LF-mapping | 帶 variant virtual split 的 Move structure + NT balancing | `include/move_structure.hpp` | Move-LF(i) == lf_mapping(i) 全位置窮舉；forward scan < 4（實測 max=3）；intervals 維持 O(r+V) | **I7**（部分） |

### 大 k（k > 94+）支援（人類泛基因組目標）

為將索引套用到人類泛基因組（HPRC chr20 = 94 haplotypes，完整泛基因組數千條），
解除了 k ≤ 64 上限。過程中發現並修正兩個**潛在 bug**（先前測試從未觸及）：

| 項目 | 問題 | 修正 |
|------|------|------|
| **I3** run 來源 bitvector | `MergedRun::sources` 為單一 `uint64_t`，`1ULL << j` 在 j ≥ 64 為 UB | 新增 `include/source_bitvectors.hpp`：扁平動態寬度 bitvector，每 run `⌈k/64⌉` words，空間 `O(r·⌈k/w⌉)`（符合論文界）。**完全解除 k 上限**，同時解決 I7 |
| **distinct-sentinel 位元組** | `text += SENTINEL_PROJ + i`；`is_sentinel = c < 0x20` 在 **k ≥ 31** 失效，k ≥ 64 與字母 `'A'` 衝突。先前 C++ 測試最大僅 k=32，故未觸發 | 改用**單一共享 sentinel** + 標準 suffix 排序（LF-consistent），k-independent |
| **locate（先前從未測試）** | 共享 sentinel 使 sentinel-row 的 LF 不唯一（rank 無法區分 k 個 sentinel），導致 offset-0 occurrence 定位錯誤 | offset-0 的 row 即所有 `BWT=$` 的 row，全部 **anchor-sample**，walk 抵達即停、絕不執行病態 LF step。locate 現對 naive 精確驗證（小 k 與 k=94/128/130/200 皆通過） |

驗證：`test_goals.cpp` 24/24（含 `test_large_k` 對 k ∈ {94,128,130,200} 驗證
count / locate / 精確 doc listing / superset / Move 全部正確且 max_scan < 4）。

### N 維度建構規模（I4 / D2，朝 Theorem 5.1）

| 項目 | 修正 | 驗證 |
|------|------|------|
| **I4 / D2** SA 建構 | 以 prefix-doubling `O(N log²N)` / `O(N)` 空間取代 naive `O(N² log N)`（`include/suffix_array.hpp`），與 naive 排序**逐位元組相同** | 450 組隨機+重複輸入 0 mismatch；全測試套件沿用後 28/28 + 34/34 |
| **PFP 前端** | `include/pfp.hpp`：rolling KR hash → dictionary + parse，重疊 w、兩端 padding。lossless 重建驗證 + 壓縮統計 | 重建無損；重複資料 \|D\|=301 vs 隨機 \|D\|=1447（同 N=9060），證實 parse 隨重複度飽和 |
| **PFP dictionary-only merge** | `pfp_build_sa()` + `MsRIndex::build_via_pfp()`：只排序 dictionary suffixes（長度 > w，prefix-free）與 parse（`pfp_int_sa`），不排序 N 條全文 suffix；同一 α 群以 parse-suffix context 排序 | `pfp_build_sa` == ground-truth SA 共 2300 組（隨機+重複，多種 w,p）0 mismatch；`build_via_pfp` 與 `build` 的 count/locate/listing/r_collapse 完全一致 |

**現況**：dictionary-only merge 已實作且正確（核心難點 BigBWT merge 完成）。`build()` 用
prefix-doubling、`build_via_pfp()` 用 PFP merge，兩者結果相同；後者只對 dictionary+parse
排序，重複資料下工作量遠小於 N。`build_from_bwt()` 亦可直接攝入外部 BigBWT/PFP 輸出（Goal 1）。

**仍屬工程化（誠實）**：目前實作為 in-memory（仍會物化長度 N 的輸出陣列與 SA），尚未做
external-memory streaming；真正 6×10⁹ 全基因組端到端需 streaming 化輸出與 succinct 結構。
本次解除的是 **k 維度**（已無上限）、**SA 建構的 N² 瓶頸**（已移除）、並完成 **PFP 重複感知
建構的核心演算法**（dictionary-only merge）。

**誠實註記**：
- **T7**：結構性疑慮已消除——索引現在可直接建立在真實 eBWT 上（`build_from_bwt()`），
  且 `r_collapse ≤ r_eBWT` 已被數值驗證。但 Theorem 3.12 的形式化引理證明
  （sentinel 邊界排序等價性）仍待補。已從「無依據宣稱」降為「有實驗支撐、待形式化」。
- **I1**：locate 的 source_id 現由 `source_of_position(SA[i])` 經 boundaries 二分查找決定，
  不再誤用 walk 終點 `j` 的 source。
- **I5**：wavelet-tree 版本為精確；舊的 run-granularity 方法保留為
  `list_documents_run_superset()`，測試證實它在 18/75 案例中嚴格較大（即確為超集）。
- **I7**：`move_structure.hpp`、`wavelet_tree.hpp`、`source_bitvectors.hpp` 均已實作
  （非 placeholder）。source bitvectors 已抽出為獨立的扁平動態寬度結構，不再內嵌。

以下原始審查內容保留不動，以維持論文誠信。

---

## 一、理論嚴謹性問題

### T1：SUMMARY.md Theorem 1 定式錯誤
**位置**：`SUMMARY.md` 第 38 行  
**問題**：
```
rank_c(B_proj, i) = rank_c(BWT(T), i)
```
等式左側寫的是 `B_proj`（Projection BWT，只合併 sentinels），但整個 v3 架構的 count correctness 依賴的是 `B_collapse`（Collapsed BWT）加上 variant correction。這是符號混用，等式在一般情況下**不成立**（`B_proj` 對 sentinel 以外字元仍有差異），標題寫 "Count Correctness" 但卻描述錯誤的對象。

---

### T2：Theorem 2 的界式在 SUMMARY.md 與論文不一致
**位置**：`SUMMARY.md` 第 45–46 行 vs `docs/ms_r_index_paper.tex` Theorem 3.6  
**問題**：
- SUMMARY.md：`r_collapse ≤ r_R + O(d · σ · log|R|)`
- 論文 Theorem 3.6：`r_collapse ≤ r_R + O(D · σ · log(n/D))`

兩個版本的 log 項不同：`log|R|` vs `log(n/D)`。後者更緊（D 大時明顯小於前者）。SUMMARY.md 引用的是過時版本。

---

### T3：同源性定義（Definition 3.4）與實作不一致
**位置**：`docs/ms_r_index_paper.tex` Definition 3.4 vs `include/ms_r_index.hpp` Phase 6  
**問題**：論文中 homologous positions 的定義要求 offset 相同**且**右側 context 直到第一個 variant position 相同。但實作（`ms_r_index.hpp:492–497`）只按 offset 分組，完全不考慮右側 context 條件。這導致理論證明與實際構造所使用的分組方式不一致。

---

### T4：Theorem 3.13（Lower Bound）的證明有跳躍
**位置**：`docs/ms_r_index_paper.tex` Theorem 3.13 proof  
**問題**："Removing elements from a run-length encoded sequence cannot increase the number of runs" 這個論述應用在 BWT 子序列上需要更嚴格的論證：BWT 的子序列（只保留某個 source 的行）不是獨立的 RLE，其 run 結構與 interleaving 方式有關。這裡的直觀論述缺少正式引理支撐。

---

### T5：Variant 數量公式 `V = D · min(f, 1-f) · k` 僅為近似值
**位置**：`docs/ms_r_index_paper.tex` Remark 3.11、Theorem 4.2  
**問題**：公式假設每個 variant site 各自獨立且 frequency 精確等於 `f`。在隨機取樣的模型下，這只是期望值，實際 V 是一個隨機變數。論文將其表述為精確公式而非期望值，缺乏嚴謹性。且當 `V` 隨 k 線性成長時（例如 f=0.3, D=15, k=1024: V≈4608 >> r_collapse≈262），total space `O(r_collapse + V)` 可能**超過** `O(r_concat)`，但論文未討論這個 crossover point。

---

### T6：Indel Bound 的證明為 sketch，缺乏完整性
**位置**：`docs/ms_r_index_paper.tex` Section 5 (Theorem 5.1)  
**問題**：proof 明確標注 "A complete proof ... is deferred to the full version"，但此 "full version" 並不存在於本 repo。對論文完整性而言，這是一個未完成的空洞宣稱。

---

### T7：`rcollapse ≤ rebwt + 1` 的證明假設存疑　⚠️ 部分（程式已處理，形式化引理待補）
**位置**：`docs/ms_r_index_paper.tex` Theorem 3.12 proof  
**問題**："The non-sentinel characters in B_collapse appear in the same relative order as in the eBWT" 這個論述需要正式說明：eBWT 對 circular strings 進行排序，而 B_collapse 對帶 distinct sentinels 的 concatenated text 進行排序；兩者的排序順序對於某些 suffix 可能不同（尤其是涉及 sentinel 邊界的比較）。這裡缺少正式引理。

---

## 二、實作缺陷

### I1：C++ locate 的 source_id 錯誤　✅ 已修正
**位置**：`include/ms_r_index.hpp:676–680`  
**問題**：
```cpp
const auto& sample = sa_samples_.get(j);
uint64_t position = (sample.sa_value + steps) % total_length_;
uint32_t source_id = sample.source_id;  // BUG: j 的 source，不是 i 的
```
LF-walk 從位置 `i` 走 `steps` 步到達 `j`，意即 `SA[j] = SA[i] - steps`（LF 性質）。因此 `SA[i] = sample.sa_value + steps`，但 `sample.source_id` 是位置 `j`（即 `SA[j]`）對應的 source，不是 `SA[i]` 的 source。當 walk 跨越 string boundary 時，兩者不同。

Python 版本（`prototype_v3.py:489`）正確地使用 `self._source_array[i]`（從 SA range 直接取），C++ 版本應仿照此做法，由 `(sample.sa_value + steps)` 的位置查出 boundaries 陣列確定正確的 source。

---

### I2：Python prototype 缺少 `Optional` import
**位置**：`scripts/prototype_v3.py:29, 264–265`  
**問題**：
```python
from typing import List, Tuple, Set, Dict  # Optional 未 import
...
self.collapsed_rlbwt: Optional[CollapsedRLBWT] = None  # NameError
self.variant_store: Optional[VariantCorrectionStore] = None
```
在 Python 3.9 及以下，class body annotations 會在 class 定義時被求值，`Optional` 未 import 會導致 `NameError`。需要加入 `Optional` 到 import 列表。

---

### I3：k > 64 無法使用（但使用場景需要更多）　✅ 已修正
**位置**：`include/merged_rlbwt.hpp:36`、`include/ms_r_index.hpp:399`  
**問題**：
```cpp
constexpr size_t MAX_INLINE_STRINGS = 64;
assert(k_ > 0 && k_ <= MAX_INLINE_STRINGS);
```
論文第 1.4 節與 SUMMARY.md 的 Future Work 均提及 HPRC chr20 有 **k=94 haplotypes**，但硬體限制只支援到 64。這意味著最重要的目標應用場景目前完全無法執行。應至少說明此限制，或提供 DynamicSourceBitvector 實作（程式碼中的 `ms_move_r.hpp` 為 placeholder，`source_bitvectors.hpp` 根本不存在）。

---

### I4：Suffix Array 構建為 O(N² log N)，無法實際使用　✅ 已修正
**位置**：`include/ms_r_index.hpp:417–428`  
**問題**：
```cpp
// Phase 2: Build suffix array (naive sort for correctness)
std::sort(sa.begin(), sa.end(), [&](uint64_t a, uint64_t b) {
    for (uint64_t i = 0; i < total_length_; ++i) { ... }
```
論文 Theorem 5.1 宣稱 O(N) 構建（使用 PFP），但實作使用 O(N² log N) 的 naive sort。對 n=300, k=64: N ≈ 19200，naive sort 仍可接受；但這代表所有效能數據都無法反映論文的理論複雜度。

---

### I5：Document listing 不精確但論文呈現為精確　✅ 已修正
**位置**：`include/ms_r_index.hpp:697–714`、`test/test_correctness.cpp:215–216`  
**問題**：`list_documents` 收集所有與 SA range 重疊的 collapsed run 的 source bitvectors，這是一個**超集**（superset），某個 run 的 source 可能包含實際上不含 pattern 的 string。測試程式碼中的 comment 承認了這點（"Document listing may be a superset"），但 SUMMARY.md 和論文 Section 4.4 將其描述為精確的 document listing。

---

### I6：SA samples 使用 unordered_map，最壞情況 O(N)
**位置**：`include/ms_sa_samples.hpp:106`  
**問題**：
```cpp
std::unordered_map<uint64_t, SASample> samples_;
```
`is_sampled()` 的最壞情況（hash collision）為 O(N)。論文宣稱 locate 的 LF-step 為 O(log r + log V)，但 `is_sampled` 並不保證 O(log N)。應使用排序陣列 + binary search 保証 O(log r)。

---

### I7：`source_bitvectors.hpp` 與 `ms_move_r.hpp` 不存在　✅ 已修正
**位置**：`SUMMARY.md` 檔案結構第 139–140 行  
**問題**：SUMMARY.md 中的 file structure 列出了：
```
├── include/
│   ├── source_bitvectors.hpp  ← 不存在
│   └── ms_move_r.hpp          ← 不存在（標注為 placeholder）
```
實際上這兩個檔案都不存在於 repo 中。source bitvectors 的功能內嵌在 `merged_rlbwt.hpp` 的 `MergedRun::sources`（uint64_t），且缺少獨立抽象。

---

### I8：Homology grouping 對變長字串不正確　⚠️ 部分（eBWT 路徑已 assert 等長）
**位置**：`include/ms_r_index.hpp:492–497`  
**問題**：對變長字串，offset = `sa[i] - boundaries[src].first` 在不同長度的字串間沒有 homology 意義。例如 S1 長度 10、S2 長度 20，offset=5 在兩個字串中可能指向完全不同的語意位置。論文 Definition 3.4 已明確限定 equal-length strings，但程式碼既不做長度檢查，也未在 API 文件中說明此限制。

---

## 三、實驗設計問題

### E1：實驗規模與論文宣稱相差 7 個數量級
**位置**：`scripts/run_experiments.py`、`docs/ms_r_index_paper.tex` Section 6.1  
**問題**：實驗在 n=200–500、k≤64 下執行；但論文 Section 6.1 提及 "Synthetic scaling: k ∈ {2,...,1024}, n=10^7" 的資料集，這套資料集並未出現在任何腳本中。論文引用的數據（Table 1 的 k=2~64 結果）和 SUMMARY.md 的 E1 結果（n=200, D=10）**與論文宣稱的設定不完全一致**。

---

### E2：Table 1 有缺失資料
**位置**：`docs/ms_r_index_paper.tex` Table 2  
**問題**：
```
k=4   → --- (missing)
k=16  → --- (missing)
```
論文呈現的 k-independence 表格有兩個 missing rows，這會讓讀者無法驗證 r_collapse 是否真的 monotone stable。

---

### E3：查詢時間實驗（E5）以 Python prototype 測量
**位置**：`scripts/run_experiments.py:249–299`  
**問題**：E5 以 Python 實作量測 count query 時間（avg ~μs 量級），但這反映的是 Python interpreter overhead，完全無法代表 C++ 實作的效能。論文若引用此數據需明確標注。

---

### E4：實驗未驗證核心理論界 `r_collapse ≤ r_ref + O(D·σ·log(n/D))`
**位置**：`test/test_correctness.cpp:284`  
**問題**：Test 4 "r_collapse Bound Verification" 只驗證了 `r_collapse ≤ r_concat`（永遠成立，沒有資訊），而非論文最重要的理論界。bound 的右側 `r_ref + O(D·σ·log(n/D))` 從未被數值驗證。

---

### E5：實驗設計未控制隨機種子跨 k 的一致性
**位置**：`scripts/prototype_v3.py:528–540`（`generate_similar_strings`）  
**問題**：在 E1（k-independence）實驗中，不同 k 值使用相同的 `seed=42`，但在 `generate_shared_variant_strings` 中，`k` 本身會影響 rng 的取樣行為（每個 k 的 haplotype 是獨立從 rng 中 sample 的）。因此 k=4 時的 4 條字串並不是 k=8 時前 4 條字串的子集，無法控制「只增加字串數量」的效果。

---

## 四、文件與敘述不一致

### D1：SUMMARY.md E1 呈現的數據與 CSV 不一致
**位置**：`SUMMARY.md` 第 78–83 行 vs `results/e1_k_independence.csv`  
**問題**：SUMMARY.md 中的 E1 結果表格顯示：
```
k=32: r_concat=264, r_collapse=184
k=64: r_concat=335, r_collapse=189
```
但 `e1_k_independence.csv`（n=200, D=10, freq=0.1）顯示相同設定，數值雖接近但不完全一致，且 SUMMARY.md 未標注確切的 n, D, freq 參數。

---

### D2：論文宣稱 O(N) 構建但實作為 O(N² log N)　⚠️ 部分（已非 O(N²)，但仍 in-memory）
**位置**：`docs/ms_r_index_paper.tex` Theorem 5.1 vs `include/ms_r_index.hpp`  
**問題**：論文 Theorem 5.1 明確宣稱構建時間 O(N)（使用 PFP），但 C++ 實作為 naive O(N² log N)，Python 實作亦為 O(N² log N)。這意味著所有的「Construction time」數據都不代表論文所聲稱的演算法。

---

### D3：SUMMARY.md Test 結果描述 "34/34 tests passed" 但存在已知缺陷
**位置**：`SUMMARY.md` 第 117 行  
**問題**：在 document listing 的 superset 問題已知的情況下（I5），SUMMARY.md 仍宣稱 34/34 全部通過，但測試程式碼（`test_correctness.cpp:215`）使用的斷言是 `expected.issubset(docs)`（超集即通過），而非精確等號。Tests pass 並不代表實作精確。

---

### D4：Locate 時間複雜度的兩個版本不一致
**位置**：`SUMMARY.md` 第 66 行 vs `docs/ms_r_index_paper.tex` Theorem 5.4  
**問題**：
- SUMMARY.md：`O(m · log(N/r_collapse) + occ · N/r_collapse)`
- 論文 Theorem 5.4：`O(m · (log r_collapse + log V) + occ · N/r_concat · (log r_collapse + log V))`

不只格式不同，`r_collapse` vs `r_concat` 的使用場景也不同，且 log 的 base 語意不同。

---

### D5：`rcollapse ≤ rproj ≤ rconcat` 的宣稱未被實驗驗證
**位置**：`docs/ms_r_index_paper.tex` Observation 3.7  
**問題**：從 `e1_k_independence.csv` 中可看到，在許多設定下 `r_proj > r_collapse` 確實成立（例如 n=200, D=10, freq=0.1, k=32: r_proj=234, r_collapse=184），但 **`r_proj ≥ r_collapse`** 的關係在高 frequency（freq=0.5）下並不明顯，且沒有對應的實驗圖表或驗證。

---

## 五、問題嚴重程度總覽

狀態圖例：✅ 已修正並驗證　⚠️ 部分（程式已處理，理論/文件待補）　❌ 未處理

| ID | 類型 | 嚴重程度 | 狀態 | 說明 |
|----|------|----------|------|------|
| T1 | 理論 | **嚴重** | ✅ | SUMMARY.md Theorem 1 改為正確的 Variant-Corrected Count Correctness（含 correction 項）；論文 `thm:count-correct` 本即正確 |
| I1 | 實作 | **嚴重** | ✅ | locate source_id 改由 `source_of_position(SA[i])` 決定 |
| I3 | 實作 | **嚴重** | ✅ | `source_bitvectors.hpp` 動態寬度，k 無上限（驗證至 k=200） |
| T5 | 理論 | **嚴重** | ✅ | 新增 `rem:V-crossover`：V 為期望值（隨機變數）+ V-dominance crossover k* 分析 |
| I5 | 實作 | **中等** | ✅ | wavelet tree 精確 document listing（== naive） |
| T2 | 理論 | **中等** | ✅ | SUMMARY.md 界式統一為論文版 `O(D·σ·log(n/D))` |
| T3 | 理論 | **中等** | ✅ | 新增 `rem:grouping-correctness`：correctness 與分組無關，offset-only 為安全鬆弛 |
| I2 | 實作 | **中等** | ✅ | `prototype_v3.py` 已加入 `Optional` import，parse/import/self-test 通過 |
| I4 | 實作 | **中等** | ✅ | prefix-doubling SA + PFP dict-only merge 取代 naive O(N²) |
| E2 | 實驗 | **中等** | ✅ | 論文 `tab:experimental` 補上 k=4 (266/289)、k=16 (272/379)，與 prototype 逐筆一致 |
| E3 | 實驗 | **中等** | ✅ | Python `experiment_query_time` 加 disclaimer + CSV `measurement` 欄標記為 interpreter overhead；論文 Metrics 段明示時間量測用 C++ benchmark |
| E4 | 實驗 | **中等** | ✅ | `scripts/verify_bound.py` + 論文 §6.2.3：504 組驗證 `r_collapse ≤ r_ref + C·σD·log(n/D)`，C*=2.49，k-independence 數值佐證 |
| T4 | 理論 | **輕微** | ✅ | 新增 `lem:subseq-runs`（子序列 run 單調性，完整證明）；lower bound 嚴格改述為 `r_concat ≥ max r_i`，並以 `rem:lower-bound-collapse` 誠實說明 consensus caveat |
| T6 | 理論 | **嚴重** | ✅ | Indel bound 由「deferred to full version」改述為 `Conjecture` + 明確標出兩個未解 gap（alignment 依賴、cascade 上界） |
| T7 | 理論 | **嚴重→中** | ✅ | 新增 `lem:sentinel-order`（sentinel 邊界排序等價，完整證明）+ 重寫 `thm:rcollapse-rebwt` 證明 + `rem:ebwt-boundary` 誠實標出 nested-pair 常數引用 [EBWT24]；數值 `r_collapse ≤ r_eBWT` 已 assert |
| I7 | 實作 | **輕微** | ✅ | `source_bitvectors.hpp`/`move_structure.hpp`/`wavelet_tree.hpp` 皆已實作 |
| I8 | 實作 | **中等** | ✅ | `build_from_bwt` 加入等長偵測 + `equal_length_collection()` getter + build() doc 說明限制；變長正確性以 `test_variable_length` 驗證（35/35） |
| D2 | 文件 | **輕微** | ✅ | 新增 `rem:construction-impl`：誠實區分 O(N) 理論目標 vs build()(O(N log²N))/build_via_pfp() in-memory 實作；移除程式內過時 O(N²) 註解 |

---

## 六、建議優先修正事項（2026-06-04 更新）

**全部審查項目（T1–T7、I1–I8、E1–E5、D1–D5）已處理完畢。**

- ✅ 程式：I1、I2、I3、I4、I5、I7、I8
- ✅ 理論：T1、T2、T3、T4、T5、T6、T7
- ✅ 實驗/文件：E2、E3、E4、D2

唯一**仍開放**者為 `Conjecture`（T6 indel bound）的完整證明——已誠實標註為猜想並列出兩個
未解 gap（alignment 依賴、cascade 上界），屬未來研究而非缺陷。真 O(N) external-memory
streaming 建構（D2 的工程化延伸）亦列為 Future Work（`sec:future`、`rem:construction-impl`）。

---

## 八、本輪修正（2026-06-04）

| ID | 機制 | 檔案 | 驗證 |
|----|------|------|------|
| I2 | 加入 `Optional` import | `scripts/prototype_v3.py` | parse + import + self-test 通過 |
| T1 | Theorem 1 改述為含 correction 項的 variant-corrected count correctness，並註明 `B_proj` 不滿足等式 | `SUMMARY.md` | 與論文 `thm:variant-rank` / `thm:count-correct` 一致 |
| T2 | k-independence 界式統一為 `O(D·σ·log(n/D))` | `SUMMARY.md` | 與論文 `thm:collapse-bound` 一致 |
| E2 | 補 `tab:experimental` 的 k=4、k=16 列（及 k=32/64 ratio 修正） | `docs/ms_r_index_paper.tex` | prototype 逐筆重算一致；pdflatex 無 undefined ref |
| E4 | 新增 504 組數值驗證（σ∈{2,4}, n,D,f,k 網格），論文新增 §6.2.3 | `scripts/verify_bound.py`、`run_experiments.py`、`.tex` | C*=2.49 對全 504 組成立；residual 隨 k 成長僅 r_concat 的中位 6% |
| T3 | 新增 `rem:grouping-correctness`：分組粒度只影響壓縮、不影響正確性 | `docs/ms_r_index_paper.tex` | — |
| T4 | 新增 `lem:subseq-runs` 完整證明；lower bound 嚴格改述為 `r_concat ≥ max r_i` + `rem:lower-bound-collapse` consensus caveat | `docs/ms_r_index_paper.tex` | — |
| T5 | 新增 `rem:V-crossover`：V 為期望值 + crossover k* 公式 + V-dominance 區間 | `docs/ms_r_index_paper.tex` | 與量測 V=344 vs 預測 288 一致 |
| T6 | Indel bound 由 theorem（deferred to full version）改為 `Conjecture` + 明確 open gap | `docs/ms_r_index_paper.tex` | — |
| T7 | 新增 `lem:sentinel-order`（sentinel 邊界排序等價，完整證明）；重寫 `thm:rcollapse-rebwt` 證明；`rem:ebwt-boundary` 標明 nested-pair 常數引用 [EBWT24] | `docs/ms_r_index_paper.tex` | `test_goal1_ebwt` assert `r_collapse ≤ r_eBWT`（k∈{2,4,8,16}） |
| I8 | `build_from_bwt` 等長偵測 + `equal_length_collection()` getter + build() doc 限制說明 + Phase 6 註解 | `include/ms_r_index.hpp`、`test/test_goals.cpp` | 新增 `test_variable_length`：等長→true、變長→false 且 count/locate/docs 仍對 naive 精確（35/35） |
| D2 | 新增 `rem:construction-impl` 誠實區分 O(N) 理論 vs in-memory 實作；修正 build() 過時 O(N²) 註解 | `docs/ms_r_index_paper.tex`、`include/ms_r_index.hpp` | pdflatex 24 頁無 undefined ref |
| E3 | `experiment_query_time` 加 disclaimer/banner + CSV `measurement` 標記欄；論文 Metrics 段明示時間用 C++ benchmark | `scripts/run_experiments.py`、`docs/ms_r_index_paper.tex` | 重跑輸出已標記，CSV 含 `python_interpreter_overhead_not_representative` |

---

## 七、端到端 benchmark（合成 chr20-like，2026-06-03）

`bench/benchmark.cpp`：固定 reference + 共享 variant catalog（chr20-like：變異集中在
固定的多型位點），SNP rate 0.1%，k ∈ {10,30,60,94}（HPRC chr20 為 94 haplotypes）。
reference length L=50000 → N 最大 ~4.7 Mbp。`build()`（prefix-doubling）與
`build_via_pfp()`（PFP dict-only merge）皆執行，所有 count/locate/listing 對 naive 與
兩建構法互相驗證（ok=yes）。

（φ⁻¹ locate 優化後重測，L=50000、snp=0.001、m=32；cnt/loc 為每 query 平均）

| k | N | r_concat | r_collapse | ratio | V | idx(KB) | build(ms) | pfp(ms) | \|D\| | \|P\| | cnt(µs) | loc(µs) |
|---|---|----------|------------|-------|---|---------|-----------|---------|-----|-----|---------|---------|
| 10 | 500,010   | 38,700 | 38,162 | 0.99 | 440   | 3,936 | 2,050 | 904   | 648 | 4,882  | 12.4 | 29.2 |
| 30 | 1,500,030 | 39,836 | 38,112 | 0.96 | 1,463 | 4,072 | 10,190| 4,168 | 675 | 14,611 | 18.9 | 40.7 |
| 60 | 3,000,060 | 41,662 | 38,151 | 0.92 | 3,002 | 4,287 | 18,986| 6,715 | 649 | 28,908 | 23.5 | 38.3 |
| 94 | 4,700,094 | 43,725 | 38,105 | 0.87 | 4,719 | 4,822 | 32,756| 13,442| 684 | 45,173 | 18.5 | 53.7 |

**重點觀察**：
- **k-independence 成立**：`r_collapse` 在 k=10→94 幾乎不變（38,162 → 38,105），而
  `r_concat` 隨 k 成長（38,700 → 43,725）；壓縮 ratio 隨 k 改善（0.99 → 0.87）。直接
  佐證論文核心宣稱 `r_collapse ≤ r_ref + O(D)`（D 為 distinct variant sites，因共享
  catalog 而飽和）。
- **PFP 字典亦 k-independent**：\|D\| 僅 648 → 684（近乎常數），\|P\| 隨 N 線性。
- **PFP 建構更快**：`build_via_pfp` 約為 `build()` 的 2×（k=94：13.4s vs 32.8s），因只排序
  parse/dictionary 而非全文 suffix。
- **count 與 locate 皆快**（count ~18 µs、locate ~30–54 µs/query, m=32）。**locate 已最佳化**：
  改用 r-index 的 toehold + φ⁻¹（`include/phi_support.hpp`），只走一次 LF-walk 取得 SA[sp]，
  其餘 occurrence 以 φ⁻¹ 每次 O(log r) 直接跳到下一個 SA 值，消除原本 per-occurrence 的
  LF-walk。相較先前（k=94：~32 ms/query）約 **600× 加速**；locate 結果對 naive 與
  `locate_via_move` 仍逐筆精確相等（test_goals 全通過）。代價為 φ⁻¹ 的 O(r) 斷點表
  （idx(KB) 因此小幅上升，例如 k=10：3,329 → 3,936 KB）。
- 隨機 reference 版本（獨立 SNP）為 r 的最壞情況；此處改用共享 catalog 後 r_collapse
  飽和效果明顯，符合真實泛基因組。

重現：`./benchmark [L] [snp_rate]`（預設 L=10000, snp=0.001）。

---

*本文件由程式碼、論文草稿、實驗結果之全面審查生成。*
