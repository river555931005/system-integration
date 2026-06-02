# ms-r-index 研究嚴謹度批判性評估

> 評估日期：2026-06-02  
> 修訂日期：2026-06-02  
> 評估範圍：ms_r_index_paper.tex、appendix_proof.tex、ms_r_index.hpp、merged_rlbwt.hpp  
> 狀態圖示：✅ 已修正　⚠️ 待處理　ℹ️ 討論性問題

---

## 一、嚴重問題（影響理論正確性）

### 1. 主定理的關鍵 Lemma 自我矛盾

**位置**：appendix_proof.tex — Lemma A.2 vs. Lemma A.3

兩個 Lemma 的結論互相矛盾：

- **Lemma A.2**（collapse-eliminate）：每個 variant 位置在 cBWT 中只造成 $O(\sigma)$ 個 run break。
- **Lemma A.3**（variant-contribution）：D 個 variant 位置**合計**造成 $O(D \cdot \sigma \cdot \log(n/D))$ 個 run break，意即每個 variant 貢獻 $O(\sigma \cdot \log(n/D))$。

若 Lemma A.2 成立（每個 $O(\sigma)$），D 個加總應為 $O(D \cdot \sigma)$，而非 $O(D \cdot \sigma \cdot \log(n/D))$。論文在 Lemma A.3 悄悄將每個 variant 的貢獻升級，卻未說明與 Lemma A.2 的矛盾。

**建議修正**：二選一——
- 將 Lemma A.2 的結論改為 $O(\sigma \cdot \log(n/D))$（per variant），並修改後續用到它的地方。
- 或在 Lemma A.3 中明確說明 Lemma A.2 是一個「在無 cascade 假設下的弱化結論」，並解釋為何不能直接加總。

---

### 2. Cascade 分析是平均情況，卻被當成最壞情況

**位置**：ms_r_index_paper.tex — Theorem 3.2 proof；appendix_proof.tex — Lemma A.3 proof

主定理宣稱的 $r_{\text{collapse}} \le r_R + O(D \sigma \log(n/D))$ 是**最壞情況（worst-case）**上界，但 $\log(n/D)$ 因子來自「variant 均勻分布，相鄰距離約 $n/D$」的期望值假設：

> "當 D 個 variant 位置在長度 n 的基因體中均勻分佈時，相鄰 variant 位置之距離約為 n/D..."（Lemma A.3 proof）

均勻分布是一個 **probabilistic/average-case** 假設，並非最壞情況。真實基因體有 variant hotspot，cascade 可以任意長，最壞情況下 $\log(n/D)$ 可以是 $\log n$（單一 variant 時）。

論文雖在 Remark 2.4（LD cascade）中討論了 LD 的影響，但並未修正主定理的宣稱範疇。

**建議修正**：將主定理改為 expected-case 結論，或補充一個真正的 worst-case 上界（即便它更鬆）。

---

## 二、顯著缺陷（影響研究可信度）

### 3. 實驗規模嚴重不足

**位置**：ms_r_index_paper.tex — Section 6；experiment_real_sarscov2.py

| 項目 | 論文實驗設定 | 真實泛基因組規模 |
|------|-------------|----------------|
| 字串長度 n | 300 bp（合成）/ 1001 bp（SARS-CoV-2） | 人類基因體 ~3 × 10⁹ bp |
| 字串數 k | 最多 64（合成）/ 25（真實） | HPRC 94 個 haplotype |
| Variant 數 D | 15（合成）/ **≤ 2（SARS-CoV-2）** | 數百萬 SNP |

SARS-CoV-2 實驗的 D ≤ 2 幾乎是驗證 trivial case——只有 2 個 variant 當然 k-independent。論文聲稱泛基因組應用，卻連 chromosome 級別的測試都沒有，作者自己在 Section 7 承認：

> "For future work, we plan to evaluate on full-scale pangenomic datasets (HPRC chromosome collections)"

**建議修正**：至少加入 HPRC chr21 或 chr22 的實驗（這兩條染色體相對短且已有公開資料）。

---

### 4. 宣稱的 $O(N)$ 建構複雜度與實際實作不符

**位置**：ms_r_index_paper.tex — Theorem 4.1；ms_r_index.hpp 第 418–428 行

論文 Theorem 4.1 宣稱建構時間 $O(N)$，倚靠 Prefix-Free Parsing（PFP）。但實際實作是暴力 $O(N^2 \log N)$：

```cpp
// ms_r_index.hpp line 418-428
std::sort(sa.begin(), sa.end(), [&](uint64_t a, uint64_t b) {
    for (uint64_t i = 0; i < total_length_; ++i) { // 每次比較 O(N)
        ...
    }
});
```

這只是「prototype for correctness」，論文卻將 $O(N)$ 作為正式的複雜度宣稱，且建構定理的證明直接引用 PFP（\cite{BCGR19}），而非實際實作的演算法。

**建議修正**：明確說明實作為 proof-of-concept，並將 $O(N)$ 建構標記為「理論上可達到，但尚未實作」。

---

### 5. 下界與上界之間有巨大 gap

**位置**：ms_r_index_paper.tex — Proposition 3.10

論文自己承認：
- 下界：$r_{\text{collapse}} \ge r_R + D$（Proposition 3.10 的 tight construction 達到 $r_R + D$）
- 上界：$r_{\text{collapse}} \le r_R + O(D \cdot \sigma \cdot \log(n/D))$

Gap 達到 $O(\sigma \cdot \log(n/D))$ 倍。以 DNA（$\sigma=4$）、$n=30000$、$D=30$（$n/D=1000$）為例：

$$\text{gap} = 4 \times \log_2(1000) \approx 40 \text{ 倍}$$

**建議修正**：將此作為 open problem 更明確地陳述（Section 7 已有，但主定理旁應加 remark 提醒讀者上界的鬆緊程度）。

---

### 6. 論文定義與實作的 homologous group 概念不一致

**位置**：ms_r_index_paper.tex — Definition 3.3；ms_r_index.hpp 第 492–497 行

**論文 Definition 3.3** 定義 homologous positions 為「具有相同 right-context up to the first variant position」的位置——這個定義需要事先知道哪些位置是 variant（循環定義）。

**實作**只按偏移量分組：
```cpp
// ms_r_index.hpp line 492-497
uint64_t offset = sa[i] - boundaries[src].first;
homology_groups[offset].push_back(i);
```

對非等長字串，實作的分組方式是合理的，但和論文的語義定義不同。論文的定義應改寫為純粹基於 offset 的計算性定義，移除對 right-context 的循環依賴。

---

## 三、需要補強的地方（可修正）

### 7. Indel 定理的證明過於草率

**位置**：ms_r_index_paper.tex — Theorem 5.1 proof

Indel Bound 定理對 insertion 的處理寫道：

> "applying Lemma 3.3 to each of the ℓ extended coordinates..."

但 Lemma 3.3（single-variant run effect）是為 substitution 設計的，insertion 引入的「gap character」在部分字串中根本不存在，不能直接套用。把 gap 當成「minority allele」在數學上需要更嚴謹的定義（gap character 的 consensus behavior 不同於一般字元替換）。

**建議修正**：對 insertion/deletion 獨立陳述並證明，或明確說明 gap character 滿足 Lemma 3.3 所需的哪些性質。

---

### 8. Document Listing 的正確性沒有獨立證明

**位置**：ms_r_index_paper.tex — Theorem 4.4

論文在 Theorem 4.4 只給出了複雜度分析，沒有像 Theorem 4.2（Count Correctness）那樣給出嚴格的正確性推導。需要證明：

> 「一個 collapsed run 的 source bitvector bit $j$ = 1，當且僅當字串 $j$ 在 SA range $[sp, ep]$ 中有至少一個 occurrence。」

**建議修正**：補充一個 Document Listing Correctness theorem，或在 Theorem 4.4 的證明中加入正確性論述。

---

### 9. Locate 的時間複雜度在實務上很差

**位置**：ms_r_index_paper.tex — Theorem 4.3；Table 1

Locate 的時間複雜度包含 $N/r_{\text{concat}}$ 因子：

$$O\!\left(m(\log r_{\text{collapse}} + \log V) + \text{occ} \cdot \frac{N}{r_{\text{concat}}} \cdot (\log r_{\text{collapse}} + \log V)\right)$$

對大型 $k$：$r_{\text{concat}} = O(r_R + D \cdot k)$，$N = O(k \cdot n)$，故 $N/r_{\text{concat}} = O(n/D)$，不隨 $k$ 改善。論文在 Remark 4.2 中承認這是 open problem，但 Table 1 的比較沒有突出這個劣勢。

**建議修正**：在 Table 1 中加入 locate 的 per-occurrence 複雜度對比，並在 Discussion 中更明確說明這個瓶頸對實務應用的影響。

---

### 10. D 固定的假設在真實泛基因組中不成立

**位置**：ms_r_index_paper.tex — Theorem 3.2；Section 6

定理假設 D（variant 位置數）固定，只有 k 增加。但在真實人類泛基因組研究中，**隨著 k 增加，每個新個體都會帶來 private variants，D 也隨 k 增長**（經驗上 $D \approx O(k \log k)$）。這使得 k-independence 的實用意義需要更仔細的討論。

**建議修正**：補充一節討論 $D$ 與 $k$ 共同增長時的 $r_{\text{collapse}}$ 行為，或明確將「D 固定」列為定理的前提條件並說明其在現實中的適用範圍。

---

## 四、論文自認的未解問題（Section 7 Future Work）

以下 future work 有部分屬於**補丁性質**，反映現有工作的不完整性：

| Future Work 項目 | 實質含義 |
|-----------------|---------|
| Direct construction（不需要 full BWT） | 目前建構需要 $O(N)$ 空間的完整 BWT，實務上受限 |
| Tightening the bound（close the gap Ω(D) vs. O(Dσlog(n/D))） | 主定理上界可能差幾十倍 |
| Alignment-free cBWT | 目前需要對齊資訊，這在大規模資料中是重大瓶頸 |
| Dynamic ms-r-index | 目前為靜態索引，無法增量更新 |

---

## 五、總結評分

| 面向 | 評價 | 修正狀態 |
|------|------|---------|
| 核心想法（consensus collapse） | ✅ 有創意，方向正確 | — |
| Lemma A.2 vs A.3 矛盾 | ❌ 影響主定理可信度 | ✅ 已修正：拆分為直接效應 Lemma + Cascade Lemma，各自正確陳述 |
| Cascade 分析 average-case vs worst-case | ❌ 定理範疇不明確 | ✅ 已修正：主定理改為 expected-case，加入 Remark 說明 worst-case 與 D 固定假設 |
| Homologous group 定義不一致 | ⚠️ 需統一 | ✅ 已修正：Definition 3.3 改為純 offset 計算定義，移除循環語義 |
| $O(N)$ 建構未實現 | ⚠️ 理論與實作脫節 | ✅ 已修正：加入 Remark 說明 prototype 為 $O(N^2 \log N)$，O(N) 為未來工程工作 |
| Indel 證明草率 | ⚠️ gap character 處理不嚴謹 | ✅ 已修正：補充 gap character 的 consensus 行為與 Lemma 適用性驗證 |
| Document Listing 正確性 | ⚠️ 缺獨立證明 | ✅ 已修正：加入 Theorem（Document Listing Correctness）含完整充分/必要性證明 |
| D 固定假設的現實適用性 | ℹ️ 需討論 | ✅ 已修正：在主定理 Remark 中明確說明 D 隨 k 增長的情況 |
| 下界/上界 gap 過大 | ⚠️ 上界意義有限 | ✅ 已修正：在主定理 Remark 中明確量化 gap，標記為 open problem |
| 實驗規模 | ❌ 嚴重不足 | ⚠️ 未修正（需實際跑大規模實驗，非論文文字可修正） |
| Locate 複雜度實務劣勢 | ℹ️ 需在 Table 中更明顯呈現 | ⚠️ 未修正（建議後續在 Table 1 加 per-occurrence 欄位） |

**整體評估（修正後）**：理論部分的嚴謹度已顯著提升——主要矛盾已消除，各定理的範疇清晰標示為 expected-case 或 worst-case，定義統一，Document Listing 補上正確性證明。剩餘未修正項目（實驗規模、Locate 複雜度呈現）屬於工程/實驗類，需實際執行才能處理。
