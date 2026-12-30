# Zhang et al. (2022) · Selected passages for the CNN reconstruction

Only the cited passages, examples, figures and Table 1 are transcribed. Figure 2 is read from the green 10 × 10 array. The small symbol in position 83 is transcribed as Bi, atomic number 83. The duplicate training values printed in Table 1 are retained.

## PDF page 1

<!-- p001-b001 -->
Prediction of glass forming ability of bulk metallic glasses based on convolutional neural network

<!-- p001-b002 -->
Ting Zhang, Zhilin Long, Li Peng, Zhuang Li. Journal of Non-Crystalline Solids 595 (2022) 121846. https://doi.org/10.1016/j.jnoncrysol.2022.121846

## PDF page 2

<!-- p002-b001 -->
First, we deleted duplicate data with the same element composition and element percentage when collecting data. Then, the controversial data with the same component and different Dₘₐₓ values in different reports are also deleted. Finally, the data with Dₘₐₓ value less than 1 mm were erased. Through the above selection, a data set including 1888 data is established.

<!-- p002-b002 -->
![figure](assets/fig2.png)



<!-- p002-b003 -->
Fig. 2. The mapping relation between feature map and periodic table. It indicates that the position point of feature map is in the order of the periodic table.

<!-- p002-b004 -->
![figure_detail](assets/fig2-order.png)

```
H He Li Be B C N O F Ne
Na Mg Al Si P S Cl Ar K Ca
Sc Ti V Cr Mn Fe Co Ni Cu Zn
Ga Ge As Se Br Kr Rb Sr Y Zr
Nb Mo Tc Ru Rh Pd Ag Cd In Sn
Sb Te I Xe Cs Ba La Ce Pr Nd
Pm Sm Eu Gd Tb Dy Ho Er Tm Yb
Lu Hf Ta W Re Os Ir Pt Au Hg
Tl Pb Bi Po At Rn Fr Ra Ac Th
Pa U Np Pu Am Cm Bk Cf Es Fm
```

## PDF page 3

<!-- p003-b001 -->
![figure](assets/fig3.png)



<!-- p003-b002 -->
Fig. 3. The structure of convolution neural network.

<!-- p003-b003 -->
And in order to give full play to the advantage of convolutional neural network (CNN) in processing grid structure data, each sample is mapped to a 10 × 10 feature map, in which a position point represents an element, and its value is the proportion of the element in the formula.

<!-- p003-b004 -->
And the activation function called Rectified Linear Unit (Relu) is selected in this work, which is defined as f(x) = max(0,x).

<!-- p003-b005 -->
\(E_{\mathrm{MAE}}=\frac{1}{n}\sum_{i=1}^n|\widehat y_i-y_i|\) (4)

<!-- p003-b006 -->
In this work, the preprocessed data are randomly divided into two subsets, 80% of which are training set and 20% are test set.

<!-- p003-b007 -->
In convolution layer, the number of convolution kernels is 24 and 24, respectively, and the size of it is 3 × 3. In pooling layer, the size of its kernels is 2 × 2. In full connection layer, the number of neurons is 128, 32 and 1 respectively. Some other parameters are set as follows: the training epoch is set to 5000, and the batch is 128.

## PDF page 4

<!-- p004-b001 -->
Table 1. Values of Eₘₐₑ, Eᵣₘₛₑ and R² obtained for our model.

| | No. of BMGs | E_MAE | E_RMSE | R² |
|---|---:|---:|---:|---:|
| training set | 1503 | 0.2984 | 0.2984 | 0.9745 |
| test set | 385 | 1.4374 | 2.4061 | 0.8137 |

<!-- p004-b002 -->
For this work, the loss function is mean absolute error (Eₘₐₑ), i.e. Eq. (4).

<!-- p004-b003 -->
![examples](assets/p4-examples.png)

Zr41.2Ti13.8Cu12.5Ni10Be22.5 (Measured Dₘₐₓ 50 vs Predicted Dₘₐₓ 25.289) […] Zr50Cu40Al10 (Measured Dₘₐₓ 22 vs Predicted Dₘₐₓ 7.272)

## PDF page 5

<!-- p005-b001 -->
The comparison shows that the test residual variance is much larger and the difference between the training and the test-R2 values indicate that the overfitting is observed in our model.

## PDF page 6

<!-- p006-b001 -->
Data availability

No data was used for the research described in the article.

## PDF page 7

<!-- p007-b001 -->
Supplementary materials

Supplementary material associated with this article can be found, in the online version, at doi:10.1016/j.jnoncrysol.2022.121846.
