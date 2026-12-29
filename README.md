# Short answers to four questions on degrees, distances and eigenvalues of graphs

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

A graph here is a network: some points, called vertices, and some lines between them, called edges. The degree
of a vertex is the number of its edges. The paper in this repository, [paper.tex](paper.tex), answers four
questions about graphs that others asked in print. They are independent of each other.

| Section | Asked by | Question | Answer |
| --- | --- | --- | --- |
| 2 | Y. Caro, Zs. Tuza [1], Problems 46 and 50 | How dense can the densest part of a graph and the densest part of its complement, the graph of all missing edges, be at the same time? | Best is one group in which everybody is joined to everybody, and nothing else. For the product the group has about 58 percent of all vertices, for the sum half of them. No other graphs are as good. |
| 3 | S. Hafeez, R. Farooq [2], Conjecture 4.10 | Does the path have the largest inverse sum indeg energy of all trees with n vertices? | Only for n up to 6 and for n = 8 |
| 4 | S. Antunović, T. Kokan, T. Vojković, D. Vukičević [3], Conjecture 5 | Is some vertex always at least as close to all others as the vertices of a cycle are, if closeness is measured with exponential weights? | Yes, and for every other decreasing weight, too. Only paths and cycles are not better than the cycle. |
| 5 | M. R. Kannan, N. Kumar, S. Pragada [4], Conjecture 4.7 | Does the largest eigenvalue of the normalized Laplacian show whether a gain graph is balanced? | No. Four vertices are enough for a counterexample, and three are not. |

**The answer on the inverse sum indeg energy was partly known.** Shivam Patel refuted that conjecture first, in a [solution on MathDB](https://mathdb.com/p/i2ad791fa55d/the-extremal-inverse-sum-indegree-energy-conjecture-for-tree) of August 2026, with the same tree on seven vertices and a family of larger ones. The first version of this paper did not know it. New here is the answer for every number of vertices.

The paper is on Hexagon: [hexagon:2612.07646](https://hexagonmath.org/2612.07646).

## Examples that fit on this page

### A tree that beats the path

Take one vertex with three legs of two vertices each. Its inverse sum indeg energy is
(40 + 8 sqrt(67))/15 = 7.0322, and that of the path with seven vertices is 7.0211.

### A gain graph

Four vertices 1, 2, 3, 4, all joined except 3 and 4. The edge from 1 to 3 has the gain i, the edge from 2
to 4 has the gain (4+3i)/5, and the others have the gain 1. The spectral radius of the normalized Laplacian is 5/3, the same
as with all gains 1.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes about half a minute. It runs four programs, one for every
section: mad_product.py, isi_energy.py, distance_sums.py and gain_graphs.py. They compute with whole numbers and
fractions. The last line has to be CONFIRMED.

    python3 second_check.py

This takes about half a minute. It shares no code with the other programs and uses other methods. It needs the file
graphs.json, which has all 1044 graphs with seven vertices. Both programs run on GitHub after every change.

The proofs in the paper hold for all numbers of vertices. Only one of them uses a computation: in Section 3 the trees with at
most 8 vertices, and one tree for every n from 9 to 96, are compared with the path by isi_energy.py, without rounding errors.

## Earlier work

- Caro and Tuza [1] found the largest sum and the graphs named above. New here are the largest product and the fact that no
  other graphs are extremal. H.-J. Lai and G. Weng proved similar bounds for a related number in 1995.
- That the star has the smallest inverse sum indeg energy of all trees, the other half of the conjecture in [2], was proved by H.
  Hatefi, H. Abdollahzadeh Ahangar, R. Khoeilar and S. M. Sheikholeslami.
- For the plain sum of distances the inequality of the third question goes back to B. Zelinka [5], who proved it for trees in 1968.
  With the case of equality it is a theorem of M. Aouchiche and P. Hansen (2011). The authors
  of [3] proved their conjecture for graphs that stay connected if any one vertex is removed.
- The authors of [4] proved their conjecture for bipartite graphs.

How the work was made is stated in the Acknowledgments of the paper.

1. Y. Caro and Zs. Tuza, [Nordhaus-Gaddum-type theorems for maximum average degree](https://arxiv.org/abs/2505.04929),
   *Journal of Graph Theory*, 2026.
2. S. Hafeez and R. Farooq, [Inverse sum indeg energy of graphs](https://arxiv.org/abs/1905.03948), *IEEE Access* 7 (2019),
   100860-100866.
3. S. Antunović, T. Kokan, T. Vojković and D. Vukičević, [Exponential generalised network
   descriptors](https://arxiv.org/abs/1712.01245), *Advances in Mathematics of Communications* 13 (2019), 405-420.
4. M. R. Kannan, N. Kumar and S. Pragada, [Normalized Laplacians for gain graphs](https://arxiv.org/abs/2009.13788),
   *American Journal of Combinatorics* 1 (2022), 20-39.
5. B. Zelinka, [Medians and peripherians of trees](https://dml.cz/dmlcz/104654), *Archivum Mathematicum (Brno)* 4 (1968), 87-95.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper, data and text: CC BY 4.0. See [LICENSE](LICENSE) and [LICENSE-TEXT.md](LICENSE-TEXT.md). To cite
this work, use [CITATION.cff](CITATION.cff) or the "Cite this repository" button on GitHub.
