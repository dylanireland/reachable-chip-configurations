# The number of reachable chip configurations is eventually a quasipolynomial

By Dylan Ireland, December 2026. Not peer reviewed. Corrections are welcome: please open an issue.

The paper is on Hexagon: [hexagon:2612.10457](https://hexagonmath.org/2612.10457).

Put c chips on one point of a network and let them move by a simple rule. How many different positions can
occur? In 2011 J. Schneider conjectured that for large c the answer is given by a formula of a certain kind [1].
The paper in this repository, [paper.tex](paper.tex), proves this for every network.

## The game

Take a network of n points, some of them joined by lines, and put chips on the points. A point may fire if it has
at least as many chips as lines: then it sends one chip along each of its lines. This is called chip-firing.

For example, take a triangle and put 4 chips on the first point. Written as (first, second, third), the
positions are

| Position | What can fire | Next position |
| --- | --- | --- |
| 4, 0, 0 | first point | 2, 1, 1 |
| 2, 1, 1 | first point | 0, 2, 2 |
| 0, 2, 2 | second or third point | 1, 0, 3 or 1, 3, 0 |
| 1, 0, 3 | third point | 2, 1, 1 |
| 1, 3, 0 | second point | 2, 1, 1 |

So 4 chips give 5 positions. We write R(4) = 5. For 0, 1, 2, ... chips on the triangle the numbers are

    1, 1, 2, 2, 5, 7, 8, 12, 15, 17, ...

## The question and the answer

For the triangle Schneider found a formula. For c = 1, 2, 3, ...

    R(c) = (c^2 + 3c - 6) / 6     if c is divisible by 3
    R(c) = (c^2 + 3c + 2) / 6     otherwise

Such a function is called a quasipolynomial: a polynomial whose coefficients may depend on the remainder of c
for some fixed divisor, here 3. The conjecture says that for every connected network with n points there is such a
formula of degree n - 1 that is right for all large c.

This is true, also if two points may be joined by more than one line. The first coefficient is always

    1 / ((n-1)! * k)

where k is the number of spanning trees of the network, that is, the number of ways to pick n - 1 lines that still
connect everything.

How large does c have to be? The paper of 2011 suggested 2E - n, where E is the number of lines. This is not enough.
If the points form a row and the chips start on the second point, the formula is right exactly from
c = (n-1)(n-2)/2 on, for every n from 4 on. For a row of 10 points this is 36, while 2E - n is 8.

## The idea of the proof

Suppose that a position cannot be reached. Then there is a short proof of that: a certificate, found by Hujter, Kiss
and Tóthmérész [2]. With its help the sentence "this position can be reached from c chips" can be written as a formula
that uses only whole numbers, sums, comparisons and the words "there is" and "for all". Ginsburg and Spanier [3]
showed in 1966 that all sets that can be described in this way have a very regular structure. Counting such a set gives
a quasipolynomial.

## Check it

    python3 verify.py

This needs Python 3.8 or later and no other packages, and it takes less than a minute. The last line has to be
CONFIRMED. The program knows only the rules of the game. It plays all possible moves on all connected networks with up
to 5 points (without double lines) and on all trees with 6 or 7 points, for small numbers of chips. It counts the
positions, compares the numbers with the formulas in the file quasipolynomials.json, and prints the table of the paper.

    python3 second_check.py

This also takes less than a minute. It shares no code with the first program and does not play the game: it finds out for
every position separately whether it can be reached. Both programs run on GitHub after every change.

The formulas in the file were found by a computer from the numbers R(c), for up to 240 chips. Apart from a few cases
in the paper they are not proved. That there is a formula for every network rests on the proof, which does not use
the programs.

## Earlier work

- J. Schneider [1] made the conjecture and proved it for the triangle. The same paper shows how fast R(c) grows, and
  that there is a quasipolynomial if a point may also fire when it has too few chips.
- The main step of the proof was known in other words. Chip-firing together with the move "add a chip at the start" is
  what computer scientists call a persistent Petri net. H. Müller [4] and E. W. Mayr [5] proved around 1980 that the
  positions which such a system can reach always form a set with the regular structure mentioned above. L. H. Landweber
  and E. L. Robertson [6] had done this before for a smaller class. The paper explains the connection. Its own proof is
  direct and does not use these theorems.
- The certificate is due to B. Hujter, V. Kiss and L. Tóthmérész [2].

How the work was made is stated in the Acknowledgments of the paper.

## What stays open

The paper gives no simple rule for the divisor in the formula, for the number of chips from which on the formula is
right in other networks, or for the meaning of the other coefficients.

## References

1. J. Schneider, [Enumeration and quasipolynomiality of chip-firing
   configurations](https://arxiv.org/abs/1104.0279), preprint, 2011. Conjecture 7.1.
2. B. Hujter, V. Kiss and L. Tóthmérész, [On the complexity of the chip-firing reachability
   problem](https://arxiv.org/abs/1507.03209), *Proceedings of the AMS* 145 (2017), 3343-3356.
3. S. Ginsburg and E. H. Spanier, [Semigroups, Presburger formulas, and
   languages](https://doi.org/10.2140/pjm.1966.16.285), *Pacific Journal of Mathematics* 16 (1966), 285-296.
4. H. Müller, [Decidability of reachability in persistent vector replacement
   systems](https://doi.org/10.1007/BFb0022522), *Mathematical Foundations of Computer Science 1980*, 426-438.
5. E. W. Mayr, [Persistence of vector replacement systems is decidable](https://doi.org/10.1007/BF00289268),
   *Acta Informatica* 15 (1981), 309-318.
6. L. H. Landweber and E. L. Robertson, [Properties of conflict-free and persistent Petri
   nets](https://doi.org/10.1145/322077.322079), *Journal of the ACM* 25 (1978), 352-364.

The paper has the full list of references.

## License and citation

Programs: MIT License. Paper, data and text: CC BY 4.0. See [LICENSE](LICENSE) and
[LICENSE-TEXT.md](LICENSE-TEXT.md). To cite this work, use [CITATION.cff](CITATION.cff) or the "Cite this
repository" button on GitHub.
