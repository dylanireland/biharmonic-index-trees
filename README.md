# The biharmonic index of trees: another proof of a conjecture of Siami and Motee

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10452](https://hexagonmath.org/2612.10452).

Which networks without closed loops suffer most from noise, and which ones least? In 2014 M. Siami and
N. Motee conjectured that a simple chain is the worst and a star the best [1]. In 2021 Z. Lin stated the same
conjecture as a question about a number called the biharmonic index [2]. Myeongjin Kang was the first to publish a proof for
networks without closed loops, on 17 November 2026 [7]. The paper in this repository,
[paper.tex](paper.tex), was made public on 25 December 2026 and gives another proof, found without knowledge of that one. It
has the same main steps. Earlier versions of this page and of the paper wrongly presented the result as new.

## The question

Think of a group of vehicles that try to stay together while random pushes disturb them. Each one watches only
the vehicles it is connected to. How far they drift apart in the long run depends on the network of the
connections through a single number: add up 1/x^2 over certain numbers x that belong to the network, its nonzero
Laplacian eigenvalues. If there are n points, n times this sum is the biharmonic index BH.

For a tree, which is a connected network without closed loops, there is another way to compute it. Take two
connections e and f, or the same one twice, and count the pairs of points for which the way from one to the
other uses both. Do this for all choices of e and f and add up the squares of these counts. The result is n
times BH.

For example, the chain with 4 points has the connections 1, 2, 3 and these counts:

| | 1 | 2 | 3 |
| --- | --- | --- | --- |
| 1 | 3 | 2 | 1 |
| 2 | 2 | 4 | 2 |
| 3 | 1 | 2 | 3 |

The squares add up to 52, so BH = 52/4 = 13. In the star with 4 points, where one point is connected to the
three others, the counts are 3 in the diagonal and 1 everywhere else. Here BH = 33/4 = 8.25.

## The answer

For every tree with n points, n at least 3,

    n(n-2) + 1/n  <=  BH  <=  n(n^2-1)(2n^2+7)/180

Only the star reaches the number on the left, and only the chain (mathematicians say path) the one on the right.
The chain even has the largest index among all connected networks with n points, trees or not.

For n = 10 the two numbers are 80.1 and 1138.5.

## The idea of the proof

In the star all counts are as small as they can be, so it has the smallest sum. If a tree is not a chain, then
there is a point where two loose ends meet: two simple chains that start at this point and end somewhere. Cut
off one of them and attach it to the end of the other one. The new tree has one loose end less, and its sum of
squares is larger. This is the main step. The difference can be written as a sum in which every term is positive.
After a few such steps the tree is a chain.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes less than half a minute. The last line has to
be CONFIRMED. The program computes BH from its definition, with exact fractions, for each of the 985 trees with 3
to 12 points, and compares the values with the two formulas. It also carries out the main step in every possible
way on these trees and goes through all connected networks with 3 to 6 points.

    python3 second_check.py

This takes a few seconds, shares no code with the first program, and follows the proof with the counts from
above. They cover only small cases. That the statement holds for
every n rests on the proof, which does not use them.

## Earlier work

- M. Siami and N. Motee [1] stated the conjecture, computed the values for the star and the chain, and proved
  bounds that are not sharp.
- Y. Wei, R.-H. Li and W. Yang [3] asked for the extremal trees in 2021. They and Siami and Motee showed that an
  additional connection makes the index smaller, so the statement about all connected networks follows from the
  one about trees.
- Z. Lin [2] added that only the star and only the chain are extremal. Lin proved the left inequality for trees
  in which some points are far apart from each other and answered the question for two families of trees.
- C.-S. Cheng [4] proved in 1987 a general inequality for the comparison of experiments. The left inequality
  follows from it, because the numbers x have the same sum and the same product for all trees with n points. The
  paper explains this.
- Myeongjin Kang [7] proved the statement about trees with at least 5 points, including the cases of equality, and
  reports a formal proof in Lean. With the remark of Wei, Li and Yang and of Siami and Motee, the statement about all
  connected networks follows. Our proof was found independently and goes the same way. It differs in how it shows that
  the main step makes the sum larger. The remarks on noisy networks and on other powers are not in [7].
- The counts above are, up to signs and the factor n, the entries of a matrix that R. Merris [5] described and R.
  Hessert and S. Mallik [6] computed.

How the work was made is stated in the Acknowledgments of the paper.

## What stays open

Add up 1/x^p in place of 1/x^2. The star has the smallest sum for every p > 0. Does the chain have the largest
sum for every p from 1 on? This is a classical result for p = 1 and the result of the paper for p = 2. The first
program finds that it is so for p up to 8 and n up to 12.

## References

1. M. Siami and N. Motee, [Fundamental limits and tradeoffs on disturbance propagation in large-scale dynamical
   networks](https://arxiv.org/abs/1403.1494v2), preprint, version 2, December 2014. After Theorem 8. Journal
   version: *IEEE Transactions on Automatic Control* 61 (2016), 4055-4062, not available to the author.
2. Z. Lin, [The biharmonic index of connected graphs](https://arxiv.org/abs/2110.09931), *AIMS Mathematics* 7
   (2022), 6050-6065. Conjecture 5.3.
3. Y. Wei, R.-H. Li and W. Yang, [Biharmonic distance of graphs](https://arxiv.org/abs/2110.02656), preprint,
   2021. Problem 6.3.
4. C.-S. Cheng, [An optimization problem with applications to optimal design
   theory](https://doi.org/10.1214/aos/1176350370), *Annals of Statistics* 15 (1987), 712-723.
5. R. Merris, [An edge version of the matrix-tree theorem and the Wiener
   index](https://doi.org/10.1080/03081088908817955), *Linear and Multilinear Algebra* 25 (1989), 291-296.
6. R. Hessert and S. Mallik, [Moore-Penrose inverses of the signless Laplacian and edge-Laplacian of
   graphs](https://arxiv.org/abs/2005.03702), *Discrete Mathematics* 344 (2021), 112451.

7. M. Kang, [Extremal trees for the biharmonic index](https://mathdb.com/abs/2611.00095), preprint, MathDB 2611.00095,
   17 November 2026. Theorem 1.1.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
