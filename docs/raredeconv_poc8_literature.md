# RareDeconv PoC8 付録：共分散の移植の関連研究と検証用の実バルク（2026-12-15 調査）

## 0. 調査の範囲と確認の方法

- 対象：参照ベースのデコンボリューション、複数参照の統合、参照の不確実性（個体間変動）、共分散を考慮した推定（GLS・尤度）、共分散の転移学習、検証用の実バルク（真の組成つき）。
- DOI の確認方法：PubMed E-utilities（esummary）、Crossref API（`api.crossref.org/works`）、arXiv API、GEO SOFT ファイル（ftp.ncbi.nlm.nih.gov）。各論文のページや本文で確認した。**「未確認」と書いた項目は、本文や公式ページで確かめられていない。**
- 調査の限界：Google Scholar・特許・学会要旨は網羅していない。Web 検索で見つからなかったことは「先行研究がない」ことを意味しない。特に 2025〜2026 年のプレプリントは見落としがありうる。
- RareDeconv のモデル（比較の基準）：
  x = W h + e、Cov(e) = D_sampling + D_reference + Σ_t h0_t² C_t、C_t = L_t L_tᵀ + D_t（細胞型 t の平均発現プロファイルのドナー間変動。低ランク＋対角）。Woodbury で GLS を解き、潜在因子係数つきの Huber 版もある。
  仮説「共分散の移植」：自前の参照が 1〜3 ドナーのとき、W は自前の参照から取り、C_t は外部のアトラス（例 OneK1K）から借りる。

### カテゴリの定義（課題の指定どおり）

| 記号 | 内容 |
|---|---|
| C1 | 外部参照の平均発現（シグネチャ）を使う |
| C2 | 複数参照からの推定を統合する |
| C3 | 外部（または参照）の遺伝子ごとの分散を使う（重み・尤度） |
| C4 | 外部（または参照）の遺伝子間共分散を使う |
| C5 | 外部参照から、細胞型ごとの低ランク共分散を移植する |

「内部」は、推定に使う参照（またはバルク）自身から分散・共分散を推定することを指す。「外部」は、シグネチャとは別のデータから持ってくることを指す。

---

## 1. デコンボリューション手法（共分散・分散の扱いが近いものを先に）

### 1.1 最も近い先行研究（数理構造が同じ、または非常に近い）

| 手法 | 著者・年・誌 | DOI | コード | 数理モデル（1〜3行） | カテゴリ | RareDeconv との違い |
|---|---|---|---|---|---|---|
| **DECALS** | Cai B, Zhang J, Li H, Su C, Zhao H. 2024, *JASA* 119(548):2521–2532 | 10.1080/01621459.2024.2382435（arXiv:2209.04038） | 本文に記載なし（未確認） | y_i = W π_i + ε_i、**Cov(ε_i) = Σ_k π_ik² Σ^(k)**（細胞型特異的な共分散 Σ^(k) を組成の2乗で重み付け）。Σ^(k) は**バルクの残差**の積 ẑ_ij ẑ_ij' を π̂² に回帰して推定（Su et al. 2024 の方法）。補遺に制約つき GLS（Σ_i と π を交互に更新、Algorithm 3） | C4（内部：バルク多検体から推定） | **Cov(e) の式の形は RareDeconv の不一致項と同じ。** ただし Σ^(k) は多数のバルク検体（ROSMAP・GTEx）から推定し、外部アトラスは使わない。低ランク構造もない。主目的は proportion の信頼区間 |
| **DeCovarT** | Chassagnol B, Nuel G, Becht E. 2023, arXiv:2309.09557（査読付きの版は未確認） | 10.48550/arXiv.2309.09557 | https://github.com/bastienchassagnol/DeCovarT （MIT） | x_j ~ N(μ_j, Σ_j)、**y ~ N(μ p, Σ_j p_j² Σ_j)**。Σ_j は**純化した参照プロファイル**から graphical lasso で推定。尤度最大化（Marquardt–Levenberg）。パッケージには固定共分散の GLS ソルバもある | C4（参照の純化サンプルから。外部データベースの利用は「今後の課題」として Kassandra の純化サンプル DB を挙げている） | 共分散を参照から持ってくる点が最も近い。ただし (i) 平均と共分散は同じ純化データから推定（分離・移植の概念はない）、(ii) 疎な精度行列で、低ランクではない、(iii) 評価は2遺伝子の人工データのみ、(iv) 希少型・検出限界は扱わない |
| **MEAD** | Xie D, Gui L, Wang J. 2026, *JRSS-B*（arXiv:2202.06420） | 10.1093/jrsssb/qkag054 | https://github.com/DongyueXie/MEAD | y_i = U β_i + e_i。参照は M 人の scRNA-seq 個体。遺伝子ごとに、細胞型間の **K×K 共分散 V̂_g**（参照個体間）を求め、推定方程式 (ÛᵀWÛ − V̂)β = ÛᵀWy で測定誤差のバイアスを補正。重み w_g = 1/s̃_g²（s_g² = 1ᵀV̂_g1 を経験ベイズで縮小）。プラットフォームの遺伝子ごとの倍率 λ_g を誤差項に入れる。遺伝子間の依存は疎な集合で sandwich 分散に入れるだけ | C3（内部：参照個体間）。遺伝子間の依存は推論にだけ使う | 参照個体間の変動を明示的に扱う点で最も近い統計手法。ただし遺伝子間の共分散を推定量の重み（GLS）には使わない。外部からの移植もない。プラットフォーム倍率 λ_g の扱いは PoC2 の P2 補正と関係が深い |

### 1.2 参照の個体間変動・遺伝子ごとの分散を使う手法

| 手法 | 著者・年・誌 | DOI | コード | 数理モデル | カテゴリ | 違い |
|---|---|---|---|---|---|---|
| MuSiC | Wang X, Park J, Susztak K, Zhang NR, Li M. 2019, *Nat Commun* | 10.1038/s41467-018-08023-x | https://github.com/xuranw/MuSiC | 重み付き NNLS。遺伝子の重みは、多被験者の参照から求めた被験者間の分散と細胞間の分散 | C1＋C3（内部） | 参照が1被験者だと被験者間の分散を推定できない（今回も MuSiC は1サンプルで実行不可だった）。共分散は使わない |
| MuSiC2 | Fan J, Lyu Y, Zhang Q, Wang X, Li M, Xiao R. 2022, *Brief Bioinform* | 10.1093/bib/bbac430 | https://github.com/Jiaxin-Fan/MuSiC2 （未確認） | 条件間で発現が変わる遺伝子を反復して除き、MuSiC を適用 | C1＋C3 | 条件差への対処で、共分散ではない |
| SCDC | Dong M ほか 2021, *Brief Bioinform* 22(1):416 | 10.1093/bib/bbz166 | https://github.com/meichendong/SCDC | MuSiC 型の重み付き推定を参照ごとに行い、ENSEMBLE で重みを最適化して統合 | C2＋C3（内部） | 単一被験者の参照では被験者間の分散を直接推定できないと明記。共分散は使わない |
| RNA-Sieve | Erdmann-Pham DD, Fischer J, Hong J, Song YS. 2021, *Genome Res* 31:1794 | 10.1101/gr.272344.120 | https://github.com/songlab-cal/rna-sieve （未確認） | 参照の平均と遺伝子ごとの分散の行列を作り、参照とバルクの両方の雑音を明示した尤度で同時推定。信頼領域も出す | C3（内部） | 遺伝子ごとの分散（細胞間）のみ。ドナー間の共分散は扱わない |
| BLADE | Andrade Barbosa B ほか 2021, *Nat Commun* | 10.1038/s41467-021-26328-2 | https://github.com/tgac-vumc/BLADE （未確認） | 対数正規の階層ベイズ。純化プロファイルから細胞型×遺伝子の平均と分散を事前分布に | C1＋C3（外部の純化データも可） | 遺伝子ごとの分散で、遺伝子間の共分散はない |
| EPIC | Racle J ほか 2017, *eLife* | 10.7554/eLife.26476 | https://github.com/GfellerLab/EPIC | 制約つき重み付き最小二乗。重みは参照プロファイル（複数サンプル）での遺伝子ごとのばらつき。mRNA 量で補正 | C1＋C3（**外部**の参照のばらつき） | 「外部参照の遺伝子ごとの分散」の先行例。共分散ではない |
| DeMixT | Wang Z ほか 2018, *iScience* | 10.1016/j.isci.2018.10.028 | https://github.com/wwylab/DeMixT （未確認） | 3成分の対数正規の混合。既知成分の遺伝子ごとの平均・分散を参照サンプルから | C3 | 遺伝子ごとの分散 |
| MeDuSA | Song L, Sun X, Qi T, Yang J. 2023, *Nat Comput Sci* | 10.1038/s43588-023-00487-2 | 未確認 | 線形混合モデル。軌跡上の細胞状態を変量効果で | 関連は薄い（分散成分） | ドナー間の共分散は扱わない |

### 1.3 共分散を明示しない主要手法（C1 を主とする）

| 手法 | 著者・年・誌 | DOI | 数理モデル | カテゴリ | 備考 |
|---|---|---|---|---|---|
| DWLS | Tsoucas D ほか 2019, *Nat Commun* | 10.1038/s41467-019-10802-z | 重み 1/(S h)² の減衰つき重み付き最小二乗 | C1 | 重みはバルク側の予測値依存で、参照の分散ではない |
| SQUID | Cobos FA ほか 2023, *Genome Biol* 24:177 | 10.1186/s13059-023-03016-6 | バルクの変換＋DWLS | C1 | 同時に測ったバルクと scRNA の 8 データセットで評価 |
| CIBERSORTx | Newman AM ほか 2019, *Nat Biotechnol* | 10.1038/s41587-019-0114-2 | ν-SVR。B-mode / S-mode でプラットフォーム差を補正 | C1 | |
| Bisque | Jew B ほか 2020, *Nat Commun* | 10.1038/s41467-020-15816-6 | 遺伝子ごとの変換でプラットフォーム差を補正し NNLS | C1 | |
| BayesPrism | Chu T ほか 2022, *Nat Cancer* | 10.1038/s43018-022-00356-3 | scRNA 参照から事前分布、Gibbs でバルクごとの発現 Z を更新 | C1 | 不一致はバルクごとの発現の更新で吸収。ドナー間の共分散ではない |
| InstaPrism | Hu M, Chikina M. 2024, *Bioinformatics* | 10.1093/bioinformatics/btae440 | BayesPrism の高速版 | C1 | |
| UBD | Cheng Y ほか 2026, *Brief Bioinform* 27(1):bbaf711 | 10.1093/bib/bbaf711 | BayesPrism の不確実性を較正して下流に伝える | ― | 組成の不確実性で、参照の共分散ではない |
| dtangle | Hunt GJ ほか 2019, *Bioinformatics* | 10.1093/bioinformatics/bty926 | マーカーの線形モデル（対数空間） | C1 | |
| Scaden | Menden K ほか 2020, *Sci Adv* | 10.1126/sciadv.aba2619 | 疑似バルクで学習した深層学習 | C1（暗黙） | 疑似バルク生成で参照のばらつきを暗黙に学ぶ |
| TAPE | Chen Y ほか 2022, *Nat Commun* | 10.1038/s41467-022-34550-9 | オートエンコーダ | C1（暗黙） | 同上 |
| Kassandra | Zaitsev A ほか 2022, *Cancer Cell* | 10.1016/j.ccell.2022.07.006 | 9,000 超の純化 RNA-seq から人工混合を作り、勾配ブースティング木で学習 | C1（**外部のばらつきを暗黙に利用**） | 外部の大規模純化データの個体間のばらつきを、データ拡張として利用する点で「応用の発想」は近い。共分散は明示しない |
| HiDecon | Huang P ほか 2024, *Ann Appl Stat* | 10.1214/23-AOAS1829 | 細胞型の階層木に沿った正則化。希少型が対象 | C1 | 希少型が目的の先行研究 |
| HIDE | Völkl D ほか 2025, *Bioinformatics* 41(Suppl 1):i207 | 10.1093/bioinformatics/btaf179 | 階層的デコンボ、遺伝子重みを学習 | C1 | https://github.com/dvoelkl/HIDE-deconv |
| imply | Meng G ほか 2024, *Genome Med* | 10.1186/s13073-024-01338-z | 個人ごとの参照プロファイル（縦断データ） | C1（個人化） | |
| DeMixSC | Guo S ほか 2023, bioRxiv（査読版は未確認） | 10.1101/2023.10.10.561733 | 同じ検体のバルクと sc の小さなベンチマークで、プラットフォーム差の大きい遺伝子を調整 | C1＋（プラットフォーム差） | |
| cellGeometry | Lau R ほか 2026, *Nat Commun* | 10.1038/s41467-026-75762-7 | 幾何的な解法（詳細は未確認） | C1 | |
| CDSeq | Kang K ほか 2019, *PLoS Comput Biol* | 10.1371/journal.pcbi.1007510 | 参照なしの完全デコンボ（LDA 型） | ― | 検証用の in vitro 混合（GSE123604）を作成 |
| BayICE | Tai A-S ほか（bioRxiv 10.1101/732743、2019）。査読版は未確認 | ― | 階層ベイズ＋変数選択 | C1 | |

### 1.4 複数参照の統合（C2）

| 手法 | 著者・年・誌 | DOI | 内容 | 違い |
|---|---|---|---|---|
| SCDC (ENSEMBLE) | 上記 | 10.1093/bib/bbz166 | 参照ごとに推定し、重みつきで統合 | 推定値の統合で、共分散は移さない |
| ReCIDE | Li M ほか 2024, *Brief Bioinform* | 10.1093/bib/bbae422 | 単一参照の推定を、次元削減とクラスタリングで統合。希少型に強いと報告 | 同上 |
| BLEND | Huang P, Cai M, McKennan C, Wang J. 2025, *Genome Biol* 26:328 | 10.1186/s13059-025-03765-6 | 階層ベイズ。参照の凸包からバルクごとに参照を混ぜる（個人化） | 参照の平均を混ぜる。共分散の移植ではない。著者は「遺伝子間相関を考慮した複数参照のデコンボ」を今後の課題に挙げている |
| sc＋sn の統合 | Ivich A ほか 2026, *Cell Rep Methods* | 10.1016/j.crmeth.2026.101346 | scRNA と snRNA の参照を統合 | 平均の統合 |

### 1.5 参照の不確実性を論じる最近の研究（手法ではないもの）

- Ivich A ほか 2025, *Genome Biol*「Missing cell types in single-cell references…」10.1186/s13059-025-03506-9：参照にない細胞型の影響と検出。
- Zhao Y ほか 2026, *Brief Bioinform*「Evaluating reference-mixture matching…」10.1093/bib/bbag184。
- Research Square rs-11472895（2026、題名「Single-cell references can reverse, inflate and blur the associations inferred from bulk deconvolution」とみられる。著者・査読状況は未確認）：CELLxGENE の 226 データセットのうち 60% は、ドナーあたりの細胞が少ない細胞型を含む（"thin at the donor level"）。参照ドナーの組み合わせによる推定値のばらつきを、下流の解析に渡すべきだと主張。**ドナー間変動を不確実性として扱う動機は共通しているが、外部共分散を GLS に使う手法ではない**（検索結果の要約に基づく。本文は未確認）。

---

## 2. 統計側：共分散の転移・共有・縮小、外部共分散を使う GLS

| 文献 | DOI / arXiv | 内容 | RareDeconv との関係 |
|---|---|---|---|
| Li S, Cai TT, Li H. 2023, *JASA* 118(543):2171（Trans-CLIME） | 10.1080/01621459.2022.2044333 | 補助研究から精度行列を転移する。差分が疎であると仮定 | 共分散・精度行列の転移の一般論。低ランクではない |
| Zhao B, Ma C, Kolar M.（Trans-Glasso） | arXiv:2411.15624 | 多タスク推定で共通部分を取り、target で補正 | 同上 |
| Li S, Cai TT, Li H. 2022, *JRSS-B*（Trans-Lasso） | 10.1111/rssb.12479 | 高次元回帰の転移学習 | 転移学習の枠組み |
| He Y, Liu D, Sun Y, Wang Y.（TransPCA） | arXiv:2503.08397（2025） | 外部パネルから因子モデル（弱い因子）の推定を強める | **因子（低ランク）構造の転移**。C5 の統計的な先行 |
| Li Z, Qin K, He Y, Zhou W, Zhang X.「Knowledge Transfer across Multiple PCA Studies」 | arXiv:2403.07431（2024） | 複数研究の共通部分空間（Grassmann 多様体）を推定し、target 固有の部分空間を推定 | 部分空間の転移。L_t の移植の理論的な裏付けに使える |
| Chen E ほか「Transfer Denoising of Low-Rank Plus Sparse Matrices…」 | arXiv:2601.21873（2026） | 低ランク＋疎の行列の転移。構造化共分散の推定も応用例 | 低ランク＋対角の転移に近い |
| Hoff PD. 2009, *JRSS-B*（hierarchical eigenmodel） | 10.1111/j.1467-9868.2009.00716.x | 複数集団の共分散を固有構造で縮小して合わせる | 複数集団の共分散の推定 |
| Flury BN. 1984, *JASA*（共通主成分） | 10.1080/01621459.1984.10477108 | 群間で主成分の軸を共有 | 型ごと・データ間の軸共有の古典 |
| Ledoit O, Wolf M. 2004, *J Multivar Anal* | 10.1016/S0047-259X(03)00096-4 | 標本共分散を目標行列に縮小 | 外部の共分散を目標にした縮小は自然な拡張（PoC6 の V4lw） |
| Schäfer J, Strimmer K. 2005, *Stat Appl Genet Mol Biol* | 10.2202/1544-6115.1175 | ゲノミクス向けの縮小共分散 | 同上 |
| Urbut SM ほか 2018, *Nat Genet*（mash） | 10.1038/s41588-018-0268-8 | データ駆動の共分散行列を事前分布に使う | 共分散を事前分布で借りる例 |
| **GWAS 要約統計＋外部 LD 参照パネル**：LDpred（Vilhjálmsson BJ ほか 2015, *AJHG*）、SuSiE-RSS（Zou Y ほか 2022, *PLoS Genet*）、DENTIST（Chen W ほか 2021, *Nat Commun*） | 10.1016/j.ajhg.2015.09.001、10.1371/journal.pgen.1010299、10.1038/s41467-021-27438-7 | 効果量は自分のデータ、**共分散（LD）は外部の参照パネル（1000 Genomes など）から借りる**。参照パネルと本データの不一致の検出・補正（DENTIST）も研究されている | **「平均（効果）は自前、共分散は外部」の発想の確立した先例。** 分野が違うだけで、考え方としては新しくない。不一致の診断法は RareDeconv に流用できる |
| scArches（Lotfollahi M ほか 2022, *Nat Biotechnol*）、Azimuth / Seurat v4（Hao Y ほか 2021, *Cell*） | 10.1038/s41587-021-01001-7、10.1016/j.cell.2021.04.048 | 参照アトラスへの写像（ラベル転移・潜在空間） | アトラスの利用だが、共分散の移植ではない |
| 測定誤差（errors-in-variables）：Carroll RJ ほか『Measurement Error in Nonlinear Models』（CRC、第2版 2006） | DOI 未確認 | 説明変数の誤差による偏りの補正 | MEAD の理論的背景。W の誤差（参照のドナー数が少ない）を扱う上で関連 |

---

## 3. 新規性の評価：外部アトラスのドナー間共分散を、デコンボの GLS 誤差共分散に使った先行研究はあるか

### 確認できた事実

1. **Cov(e) = Σ_t h_t² C_t の形は既知。** DECALS（JASA 2024）は同じ式を使い、補遺で制約つき GLS も示している。DeCovarT（arXiv 2023）も同じ形の尤度を使う。Su ら（JASA 2024, 10.1080/01621459.2023.2297467）は、細胞型特異的な共分散をバルクから推定する方法を示している。
2. **参照から型ごとの遺伝子間共分散を取る例もある。** DeCovarT は純化した参照プロファイルの共分散を使う（glasso、疎）。外部の大規模な純化データベース（Kassandra）の利用は「今後の課題」とされている。
3. **外部参照の遺伝子ごとのばらつき（分散）を重みに使う例はある**（EPIC、BLADE、DeMixT）。参照個体間の分散を使う例もある（MuSiC、SCDC、MEAD）が、いずれも内部の推定。
4. **外部の大規模データの個体間のばらつきを暗黙に使う例はある。** Kassandra・Scaden・TAPE は、人工混合の学習で使っている。
5. **平均は自前、共分散は外部から借りるという枠組みは、GWAS の LD 参照パネルで確立している**（LDpred、SuSiE-RSS など）。参照の不一致の問題（DENTIST など）も研究されている。
6. 今回の検索では、**「シグネチャ W は自前の参照（1〜3 ドナー）から取り、細胞型ごとのドナー間の低ランク共分散 C_t = L_t L_tᵀ + D_t は外部アトラス（別のデータセット）から移植し、デコンボの GLS の誤差共分散に使う」という手法は見つからなかった。**

### (a) 数理の新規性：低い

- 誤差の共分散の形（Σ h² C_t）と GLS・尤度による推定は DECALS・DeCovarT にある。
- 低ランク＋対角と Woodbury は因子分析の標準的な道具。
- 共分散・部分空間の転移は Trans-CLIME・TransPCA・transfer PCA などで一般論がある。
- 新しさを主張できる余地は、次のような限られた点にとどまる。
  1. 不一致項の大きさを κ で較正すること（PoC7 の交差適合による予測 SD）。
  2. 移植した部分空間と自前の参照のずれについての理論（どの程度ずれると害になるか）。
  3. Huber の潜在因子係数との組み合わせ。

  いずれも論文で示す必要があり、示されていない現状では「新規」とは言えない。

### (b) 応用の新規性：中程度（不確実性が大きい）

- デコンボの文脈で、外部アトラスのドナー間共分散を GLS の誤差共分散に使う既発表の手法は、今回は見つからなかった。
- 一方で、次の点から、発想そのものは「既知の考え方を別分野に移した」ものと評価されやすい。
  - DeCovarT はすでに「参照データの共分散」を使っており、外部 DB の利用を予告している。
  - GWAS の LD 参照パネルという明確な類例がある。
- 査読では「DECALS / DeCovarT の Σ_k を外部から推定しただけ」とみなされる可能性が高い。差別化するには、次の3点を示す必要がある。
  1. 少数ドナーでの改善（自前の参照だけでは C_t を推定できない状況）。
  2. 移植元と移植先がずれたときの頑健性。
  3. 希少型の検出（FPR の較正）への効果。
- 見落としの可能性：特許（Kassandra の特許群「Systems and methods for deconvolution of expression data」など）、2026 年のプレプリント、メチル化デコンボの文献は網羅していない。

### (c) 実証上の優位性：自前で検証する

- 先行研究のベンチマークで、希少型の検出限界を直接測ったもの：DREAM（White 2024）の in silico spike-in（0.01〜40%、Wilcoxon による検出限界）。
- 誤差の共分散を考慮した手法どうしの比較（DECALS 対 DeCovarT 対 MEAD）は、今回見つからなかった。

### 主要なベンチマーク論文

| 論文 | DOI | 要点 |
|---|---|---|
| Avila Cobos F ほか 2020, *Nat Commun* | 10.1038/s41467-020-19015-1 | 変換・正規化・手法の組み合わせを評価 |
| Sturm G ほか 2019, *Bioinformatics* | 10.1093/bioinformatics/btz363 | 免疫腫瘍学の手法比較。in silico と実データ |
| Jin H, Liu Z. 2021, *Genome Biol* 22:102 | 10.1186/s13059-021-02290-6 | 11 手法、1,766 条件。雑音・未知成分 |
| Nadel BB ほか 2021, *Brief Bioinform* 22(6):bbab265 | 10.1093/bib/bbab265 | 数千の臨床検体で参照と手法を評価 |
| White BS ほか（DREAM）2024, *Nat Commun* | 10.1038/s41467-024-50618-0 | in vitro・in silico の混合。spike-in による検出限界の評価 |
| Tran KA ほか 2023, *Nat Commun* | 10.1038/s41467-023-41385-5 | 乳がんの sc 由来の疑似バルク |
| Sutton GJ ほか 2022, *Nat Commun* | 10.1038/s41467-022-28655-4 | 脳での手法比較 |
| Huuki-Myers LA ほか 2025, *Genome Biol* 26:88 | 10.1186/s13059-025-03552-3 | 前頭前野。RNAScope/IF による真値 |
| Dietrich A ほか（omnideconv） | 10.1101/2024.06.10.598226（プレプリント）。*Genome Biol* 2026 の版は 10.1186/s13059-026-03955-w（同一研究かは未確認） | 第2世代の手法のベンチマーク |
| Amblard E ほか 2025, *Genome Biol* | 10.1186/s13059-025-03897-9 | RNA とメチル化の多オミクス。in vitro の PDAC 混合 |
| HADACA3 ベンチマーク | arXiv:2606.05980（2026） | 多オミクス統合のデコンボ（詳細は未確認） |

---

## 4. 検証用の公開実バルク（真の組成つき）

優先順位：in vitro 混合（RNA・細胞の割合が既知、真の陰性あり）、PBMC 以外の組織、1% 以下の希少型。

| # | データ（論文） | アクセッション | 由来・組織 | n | 細胞型数 | 真値の測り方 | 細胞数か RNA か | 希少型（≤1%） | 真の陰性 | 生カウント | プラットフォーム | 利用条件 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 1 | **DREAM Tumor Deconvolution**（White 2024, *Nat Commun*） | GEO **GSE199324**（118 検体、カウント・TPM あり）、SRA SRP365686、Synapse syn21821096（発現）・syn21820011（真値）・syn22392130（純化）・syn22361008（spike-in）、Zenodo 10.5281/zenodo.11246197 | 免疫 11 種（健常ドナー由来）、間質 2 種・がん細胞株 2 種（HT-29、BT-483） | in vitro 96 混合（biological 60、unconstrained 36）＋純化サンプル。in silico 140 | 粗い分類 8、細かい分類 14 | 純化細胞の **mRNA を指定した比率で混合** | **RNA の割合** | biological 混合では各型 ≥ 1%（下限 0.01）。in silico spike-in は 0.01〜0.1% 刻みあり | **あり**：unconstrained の signal/decoy 設計で decoy を 0 に固定。好中球・ナイーブ CD8・メモリー B は材料不足で除外 | GEO にカウント（`GSE199324_ensg_counts.csv.gz`）。FASTQ は SRA | SMARTer Stranded Total RNA-Seq v2、NovaSeq S4、kallisto | GEO・SRA は公開。Synapse は登録が必要とみられる（条件は未確認） |
| 2 | **Amblard 2025 / HADACA**（*Genome Biol*） | GEO **GSE281204**（RNA、39 検体）、GSE281305（メチル化） | PDAC を模した in vitro 混合：腫瘍（classical・basal）、CAF、腫瘍由来の内皮、免疫（B、CD4、CD8、マクロファージ、好中球） | 30 混合＋純化 9 | 9 | Dirichlet 分布に従う既知の比率で混合 | 未確認（細胞か RNA か） | 未確認（Dirichlet なので低い割合を含む可能性） | 未確認 | `GSE281204_gene_counts_filtered.txt.gz` | GPL24676（NovaSeq 6000） | 公開 |
| 3 | **CDSeq**（Kang 2019, *PLoS Comput Biol*） | GEO **GSE123604** | 細胞株 4 種（MCF7、Hs343T〔CAF〕、hTERT-HME1、Namalwa） | 32 混合＋純化 8 | 4 | mRNA を 100 ng/µl にそろえて既知比率で混合（論文の補足表 2） | RNA | 未確認 | 純化サンプルで他型は 0 | `GSE123604_all_samples_per_gene_counts.txt.gz` | RNA-seq | 公開 |
| 4 | **Monaco 2019**（*Cell Rep*、使用済み） | GEO **GSE107011**（127 検体）、マイクロアレイ GSE106898 | PBMC：S4（4 人 × 29 種の分取）＋ S13（13 人の PBMC） | 13 | 29 | フローサイトメトリー（補足表） | 細胞数 | **あり**（pDC、好塩基球、形質芽球など） | なし | GEO は TPM 等。FASTQ は SRA | Illumina | 公開 |
| 5 | Finotello 2019 quanTIseq（*Genome Med*） | GEO **GSE107572** | 健常の PBMC | 9 | 未確認（B、T、Treg、NK、単球、DC など） | フロー | 細胞数 | 未確認（Treg・DC は低い） | なし | 未確認（TXT） | RNA-seq | 公開 |
| 6 | Racle 2017 EPIC（*eLife*） | GEO **GSE93722** | メラノーマのリンパ節転移 | 4 | 未確認 | フロー | 細胞数 | 未確認 | なし | 未確認 | RNA-seq | 公開 |
| 7 | Newman 2019 CIBERSORTx（*Nat Biotechnol*） | GEO **GSE127813** | 健常の全血 | 12 | 白血球の分画と TBNK | 臨床検査（FACS、Sysmex） | 細胞数 | 未確認 | なし | **生データは非公開**（プライバシー）。処理済みの行列のみ | RNA-seq | 公開（行列） |
| 8 | O'Connell 2024（*BMC Genomic Data*、10.1186/s12863-024-01223-z） | SRA SRP429744（検索結果に基づく。未確認） | 全血 | 138 | 好中球、リンパ球、単球、好酸球（好塩基球は未確認） | フロー | 細胞数 | 好酸球は数%、好塩基球は未確認 | なし | 未確認 | RNA-seq | 未確認 |
| 9 | Huuki-Myers 2025（*Genome Biol*） | DeconvoBuddies（Bioconductor）。GEO 等のアクセッションは未確認 | ヒト DLPFC（**PBMC 以外**） | 22 組織ブロック | 6 種程度（未確認） | RNAScope / IF | 細胞数（核） | 未確認 | なし | 未確認 | bulk RNA-seq（複数のライブラリ調製）＋ snRNA-seq | 公開（パッケージ） |
| 10 | Becht 2016 MCP-counter（*Genome Biol*） | GEO **GSE64385** | 免疫 5 種（3 ドナー）＋ HCT116 の RNA 混合 | 12 | 6 | RNA を既知比率で混合 | RNA | 未確認 | 未確認 | CEL（マイクロアレイ） | Affymetrix GPL570 | 公開 |
| 11 | Abbas 2009（*PLoS One*） | GEO **GSE11103** | 免疫細胞株（Jurkat、IM-9、Raji、THP-1）の混合 | 41（SuperSeries） | 4 | 既知比率の混合 | RNA | 未確認 | 純化サンプルあり | CEL | Affymetrix GPL570 | 公開 |
| 12 | Shen-Orr 2010（*Nat Methods*、10.1038/nmeth.1439） | GEO **GSE19830** | **ラットの脳・肝・肺**（PBMC 以外） | 42（純化を含む） | 3 | 組織 RNA を既知比率で混合 | RNA | 低い割合を含む（具体値は未確認） | **あり**（純化） | CEL | Affymetrix | 公開 |
| 13 | Hoek 2015（*PLoS One*） | GEO **GSE64655**（注：課題で挙げられた GSE64385 は Becht 2016 のもの） | PBMC と分取細胞。インフルエンザワクチンの時系列 | 56 | 6 程度 | フロー（EPIC などが真値として使用。補足表の有無は未確認） | 細胞数 | 未確認 | なし | TXT | RNA-seq | 公開 |
| 14 | Linsley 2014（PMID 25314013） | GEO **GSE60424** | 全血＋分取 6 種（各疾患） | 134 | 6 | 分取（混合の真値は未確認） | ― | ― | ― | TXT | RNA-seq | 公開 |
| 15 | SQUID の 8 データセット（Cobos 2023） | 論文の Additional file 5（Table S4）。未確認 | 細胞混合と組織 | ― | ― | 同時に取得したバルクと sc/sn | ― | ― | ― | ― | ― | ― |
| ― | SDY67（ImmPort） | ImmPort SDY67 | PBMC。フローつきとされる | 未確認 | 未確認 | 未確認 | ― | ― | ― | ― | ― | ImmPort の登録が必要（未確認） |
| ― | Zimmermann（EPIC が使用したとされる PBMC） | 未確認 | ― | ― | ― | ― | ― | ― | ― | ― | ― | ― |
| ✕ | GSE120502 | ― | Harrison 2019 *Nat Ecol Evol*（10.1038/s41559-019-0947-6）。狩猟採集民と農耕民の PBMC 刺激応答（250 検体） | ― | ― | **組成の真値はない**（Aran の研究ではない） | ― | ― | ― | ― | ― | ― |
| ✕ | Fadista の膵島（MuSiC が使用） | GSE50398（未確認） | 膵島 | 89 | ― | 真値なし（HbA1c との関連のみ） | ― | ― | ― | ― | ― | ― |

### 使い方の提案

- **最優先は DREAM（GSE199324）。** RNA の割合が既知で、decoy（真の 0）がある。純化サンプルは参照（W）としても使える。カウントは GEO から取得できる。
  - in silico の spike-in の設計（0.01〜40%）は公開されている。純化サンプルから同じ設計を再現すれば、DREAM の論文の検出限界と直接比べられる。
  - 共分散の移植の検証には、W をこの純化サンプル（ドナー 1〜2 人）から作り、C_t は OneK1K（PBMC）から移植する。免疫細胞の部分だけが対象になる。
- **PBMC 以外：** GSE281204（PDAC の in vitro 混合）、Huuki-Myers（脳）、GSE19830（ラット組織、マイクロアレイ）。
  - ただし、移植元になる多ドナーのアトラスが同じ組織にあるかを確認する必要がある（PDAC・脳は CELLxGENE に多ドナーのデータがある見込み。未確認）。
- **1% 以下の真の希少型を含む実バルク：** 確実なのは Monaco（フロー）だけ。in vitro で 1% 未満を設計した公開データは、今回は確認できなかった（DREAM の in vitro は下限 1%）。

---

## 5. 結論（新規性、不確実性つき）

- **数理面の新規性は低い。** Σ h² C_t 型の誤差共分散と、それを使う GLS・尤度は DECALS（JASA 2024）と DeCovarT（arXiv 2023）にある。共分散・低ランク部分空間の転移も統計学に一般論がある（Trans-CLIME、TransPCA、transfer PCA）。
- **応用面の新規性は中程度と見込むが、不確実性は大きい。** 「W は自前、C_t は外部アトラスのドナー間の低ランク共分散」を組み合わせたデコンボは、今回の検索では見つからなかった。ただし次の2点から、査読者は「既存の考え方の組み合わせ」とみなす可能性が高い。
  - DeCovarT は参照の共分散を使い、外部 DB の利用を予告している。
  - GWAS では「平均は自前、共分散（LD）は外部パネル」が標準の手法である。
- **主張を支えるには、次の3点の実証が必要。**
  1. 参照ドナーが少ない条件で DECALS / DeCovarT / MEAD 型より良いこと。
  2. 移植元と移植先がずれたときの診断と頑健性（DENTIST に相当する不一致の検出）。
  3. 真値つきの実データ（DREAM の in vitro 混合など）での検出限界と FPR。
- 見落としの可能性があるのは、特許、2026 年のプレプリント、メチル化デコンボの分野。論文化の前には、DECALS・DeCovarT・MEAD の引用元（被引用文献）を追う調査が必要。
