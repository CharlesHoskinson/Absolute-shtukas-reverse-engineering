# How the candidate was found

Work over the marked four-division field F. The extension E8/F has sixteen automorphisms obtained by changing the signs of t,a,c,d independently. Each of its fifteen quadratic subfields over F has degree sixteen over the rationals. I searched for a product of elements from several of these fields.

For each field searched, [field.gp](field.gp) obtains factored S-unit generators and expresses the factors in its marked sixteen-element basis. This step uses PARI's class group routines only for discovery. No class group computation in degree sixteen is assumed correct for the proof. A missing generator could make the search fail but cannot invalidate a separately checked solution.

[logs.py](logs.py) computes character logs at the Round 47 primes. When a factor vanishes modulo a test prime the search lifts the marked embedding by Newton iteration, removes the uniformizer and uses the leading unit. A column represents a factored product and the combined valuation is checked modulo the exponent precision. The final certificate handles its valuation-four case at 14369 directly.

[span.py](span.py) solves the resulting linear system modulo four. It first solves modulo two, retaining the binary kernel on columns. Each such kernel vector has even image under the original matrix. Divide these images by two and append them to the original columns modulo two. The remaining binary solve corrects the second digit while allowing changes of the initial solution by any binary kernel vector. Substitution verifies the result. [pick.py](pick.py) uses the seven retained fields. Reduction of individual exponents modulo four changes only a fourth power.

A product may have enormous height. [reduce.gp](reduce.gp) groups factors, takes the ideal with each positive valuation divided by four and rounded down, and uses lattice reduction to find a short element in the inverse ideal. Multiplying the partial product by the fourth power of that element reduces its height without changing its character. The ideal calculation at the end checks the outside divisibility. The search also tried separate blocks for the largest field expression. Intermediate products and searches are unnecessary for verification.

The optional [discovery script](discovery.sh) expects PARI/GP, a writable TMPDIR and the offline Python dependencies in the project. It is expensive. Different class group generators and lattice choices can change the representative. The small replay uses the displayed coefficients directly and should be preferred for checking the mathematical claim.
