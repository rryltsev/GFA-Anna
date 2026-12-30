# GMR-Net. Selected methods and checks

## [Page 1](p1.png)

Predicting glass-forming ability by fusing local topology and global compositional dependencies. J. He et al., Journal of Non-Crystalline Solids 690 (2026) 124254.

## [Page 2](p2.png)

Wei et al., 990 compositions, 45 elements. Cu 567, Zr 376, Al 367 occurrences.

$\phi(e_i,f_i)=[Z/100,X/4,r/2,m/200,\mathrm{group}/18,\mathrm{period}/7,\mathrm{block}/3,1_{\rm TM},1_{\rm metal},f_i]$ (1)

## [Page 3](p3.png)

$S_{\rm phys}(i,j) = \langle\tilde v_i,\tilde v_j\rangle/(\|\tilde v_i\|\|\tilde v_j\|)$ (2). $\operatorname{PMI}(i,j)=\max(0,\log(p_{ij}/(p_ip_j)))$ (3).

$H(i,j)=\alpha S_{\rm phys}(i,j)+(1-\alpha)\sigma(\operatorname{PMI}(i,j))$ (4), $\alpha=0.7$.

$\tilde H(i,j)=H(i,j)(\sqrt{f_i f_j}+\varepsilon)^\beta$ (5), $\varepsilon=10^{-12},\ \beta=0.5$. Mutual two-nearest neighbours and the 70th percentile.

$a_{ij}=[|X_i-X_j|,|r_i-r_j|,|m_i-m_j|,1_{g_i=g_j},1_{p_i=p_j},1_{b_i=b_j},S_{\rm phys},\operatorname{PMI},f_i,f_j,|f_i-f_j|]$ (6).

## [Page 4](p4.png)

Fig. 3, HAGC example Be20 Ti20 Zr20 Hf20 Ni12.5 Cu7.5. Drawn pairs Zr–Hf, Ti–Zr, Be–Ti and Ni–Cu. Fig. 4 separates test and augmentation.

## [Page 5](p5.png)

Fig. 5, attention pooling $s_i=w^\top\tanh(Wu_i)$ (13), $\mathbf g=\sum_i a_i u_i$ (14). A 32-dimensional graph embedding is combined with 30 global features.

## [Page 6](p6.png)

$\hat y=\hat y_{\rm NN}+\hat r$ (15). The paper uses concatenation inside LeakyReLU (16), followed by local softmax (17) and weighted sum (18). Fig. 6 compares GATv2 blocks.

## [Page 7](p7.png)

Fig. 7, message passing, BN, ReLU, dropout and residual (19, 20). Fig. 8, lexicographic order of symbols and masked attention after one Mamba block (21).

## [Page 8](p8.png)

AdamW with 32 samples per batch, $8\times 10^{-4}$ learning rate, $5\times 10^{-5}$ weight decay, 250 epochs. XGBoost receives 74 inputs. $PMI_{\rm fw}=n_{ij} PMI/(n_{ij}+10)$ (25), robustness check only.

## [Page 9](p9.png)

Table 2. Ours (FullModel) without augmentation, average and best R² 0.858 and 0.867, RMSE 2.285 and 2.221, MAE 1.613 and 1.564.

## [Page 10](p10.png)

Fig. 9 reports the best R² values 0.867, 0.874 and 0.899 for FullModel, CutMix and Mixup respectively.

## [Page 11](p11.png)

Table 3, 32 train and 8 test samples at Dmax up to 0.5 mm. Fig. 11, feature importance at the residual stage.

## [Page 12](p12.png)

Section 4.4 discusses external Ca–Cu–Mg and Ca–Mg–Zn systems using the Mixup variant.

## [Page 13](p13.png)

Fig. 14, Ca–Cu–Mg and Ca–Mg–Zn. Colour scales end at 8.5 and 10 mm.

## [Page 14](p14.png)

Data availability. https://github.com/YongChaoLiang/GMR-Net#

