# jaba.code

[English](README.md) | 繁體中文

jaba.code 把 jaba 規劃好的模型寫成可以讀、可以改、可以單獨執行的 R 程式。它也把演算法攤開成一張訊息圖和一張規則表，讓你逐條修改，再照改過的圖寫出程式或直接執行。

目前版本 0.1.1。這個套件還在開發中：介面可能再改，還沒有送 CRAN，也還沒有對應的論文。適合教學，也適合想知道「這個模型的 Gibbs 抽樣器或 EM 到底長什麼樣子」的時候用。

## 這個套件做什麼

| 工作 | 函數 | 說明 |
|---|---|---|
| 寫出程式 | `cond_code(cm, "gibbs")`、`cond_code(cm, "ecm")` | 一個模型的 Gibbs 抽樣器或 ECM，寫成一個純 R 函數。可以存檔（`file =`）、讀、改、執行 |
| 訊息圖 | `cond_messages(cm)` | 每個參數區塊一個節點，每個讀到它的宣告一條訊息。印出來是兩張表：節點與邊 |
| 改訊息 | `set_message()`、`add_message()`、`drop_message()` | 改一條訊息的式子、加一條、拿掉一條 |
| 改節點 | `change_node()`、`add_node()` | 換掉一個節點的更新方式，或加一個自己寫的節點 |
| 規則表 | `cond_rules(g, "gibbs" \| "em" \| "ecm" \| "marginal")` | 把演算法寫成每個節點一條規則：抽（draw）、取眾數（mode）、加總掉（sum out） |
| 改規則 | `set_rule()`、`set_order()` | 改一個節點的做法，或改一輪裡的順序 |
| 畫圖 | `cond_mermaid()`、`cond_dot()`、`plot()` | 訊息圖或規則圖，輸出 Mermaid、Graphviz DOT 或 base R 圖 |

改過的圖或規則可以交給 `cond_code()` 寫成程式，也可以交給 jaba 的 `cond_gibbs()`、`cond_ecm()`、`cond_fit()` 直接跑。

## 安裝

需要 R 4.4 以上。先裝 jaba.ir、libjaba 和 jaba，再裝 jaba.code。

```r
# install.packages("remotes")
remotes::install_github("jiewenTsai/jaba.ir")
remotes::install_github("jiewenTsai/libjaba")
remotes::install_local("jaba")           # jaba 的資料夾
remotes::install_local("jaba.code")      # 這個套件的資料夾
```

## 用法

```r
library(jaba.ir)
library(jaba)
library(jaba.code)

model <- jaba_model({
  a ~ normal(1, 0.5, dim = J, lower = 0)
  b ~ normal(0, 1.5, dim = J)
  theta ~ normal(0, 1, dim = N) |> quadrature()
  y ~ bernoulli(logit = a[item] * (theta[person] - b[item]), observed = TRUE)
})
cm <- cond_model(model, data)       # data：y、person、item、N、J
```

### 寫出抽樣器

```r
code <- cond_code(cm, "gibbs")
code                                # 印出整段程式
#> # Gibbs sampler written by jaba.code::cond_code() (jaba 0.10.0).
#> # One sweep: augmentation variables, then every block from its full conditional.
#> # cond_draw_pg() and cond_draw_tnorm() are the two samplers R does not have.
#> gibbs_sampler <- function(data, n_iter = 2000, n_burn = 1000, init = list()) {
#>   ...

eval(parse(text = as.character(code)))   # 定義 gibbs_sampler()
fit <- gibbs_sampler(data, n_iter = 2000, n_burn = 1000)
```

寫出來的 Gibbs 程式只向 jaba 借兩個 R 沒有的抽樣函數：`cond_draw_pg()`（Pólya–Gamma）和 `cond_draw_tnorm()`（截斷常態）。其餘都是 base R。`cond_code(cm, "ecm")` 寫出來的 ECM 不需要 jaba。

### 看訊息圖

```r
g <- cond_messages(cm)
g
#> nodes
#>  node  elements update messages
#>  a       5      normal 2
#>  b       5      normal 2
#>  theta 200      normal 2
#>
#> edges (for gamma messages c1 is the row scale at 1 and c0 the row mean)
#>  from       to    kind   rows group  c1                        c0
#>  prior norm a     normal    5
#>  y (logit)  a     normal 1000 item   (theta[person] - b[item]) 0
#>  prior norm b     normal    5
#>  y (logit)  b     normal 1000 item   (-a[item])                a[item] * theta[person]
#>  prior norm theta normal  200
#>  y (logit)  theta normal 1000 person a[item]                   a[item] * (-b[item])

plot(g)                             # 或 cat(cond_mermaid(g))、cat(cond_dot(g))
```

每條邊是一個宣告送給一個節點的訊息。logit 的列經過 Pólya–Gamma 擴充後是常態訊息，線性預測式寫成 `c0 + c1 * x`，表上列的就是 `c1` 和 `c0`。

### 用規則定義演算法

```r
r <- cond_rules(g, "ecm")
r
#>  node      messages               act
#>  (augment) at every grid point    mean
#>  a         averaged over the grid mode
#>  b         averaged over the grid mode
#>  theta     at every grid point    sum out
#> One pass is one ECM iteration for the posterior mode with the summed-out node integrated out.

r2 <- set_rule(r, "b", "draw")      # 難度改成用抽的（隨機 EM 的一種）
fit <- cond_fit(r2, n_iter = 500, n_burn = 250)
cond_code(r2)                       # 或把這套規則寫成程式
```

四套內建的規則是 `"gibbs"`（每個節點都抽）、`"em"`（每個節點都取眾數）、`"ecm"`（積分變數加總掉，其餘取眾數）和 `"marginal"`（積分變數加總掉，其餘抽）。抽與取眾數混用時照樣會寫出程式，並在開頭警告：它跑起來像抽樣器，但抽出來的不是事後分配的樣本。

## 相關套件

| 套件 | 做什麼 |
|---|---|
| jaba.ir | 模型語言 `jaba_model()`、圖的中間表示、參數轉換、宣告層級的圖計畫。其他套件都讀它 |
| jaba | 從圖規劃條件更新，跑 Gibbs 與 ECM（C++ 核心）。jaba.code 讀它的模型與計畫 |
| jaba.code | 這個套件 |
| jaba.rtmb | RTMB 引擎。每個未知數各用自己的積分方法，外層 ML、ELGM 或 MCMC |
| jaba.torch | R torch 引擎。把模型寫成 lumos 的函數模型，做 MML、MAP、Laplace、變分與抽樣 |
| lumos | float64 的 torch 原語、雙射、求積與批次引擎，jaba.torch 的底層 |
| libjaba | header-only 的 C++ 核心，jaba 連結它 |

## 已知限制

- 訊息與節點的修改只在 jaba 與 jaba.code 裡有效。jaba.rtmb 和 jaba.torch 從模型的聯合密度出發，沒有「一條訊息」可以接。要讓其他引擎也看到改動，請改模型的宣告。
- `cond_code()` 寫不出來的模型會停下來，訊息以 `jaba: cond_code() cannot write this model yet` 開頭並說明原因。

## 授權

jaba.code 是自由軟體，以 GNU General Public License 第 3 版或之後的版本（GPL (>= 3)）釋出，全文見 [LICENSE.md](LICENSE.md)。Copyright (C) 2026 Jie-Wen Tsai。
