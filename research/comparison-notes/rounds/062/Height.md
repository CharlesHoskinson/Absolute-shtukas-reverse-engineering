# Height evidence at the close of Round 62

[IR42](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/research/independent/44-two-modifications.md) and [IR43](https://github.com/JoseBrox/Absolute-shtukas-reverse-engineering/blob/63189622796cde44a685e1d8b15aa982fa5b3d93/research/independent/45-general-height.md) arrived together in the seven changed files. Both are Brox reconstructions pending independent review. The finite output matches the IR42 checkpoint, including 4,320 power tests and 1,665 mixed tests. Those computations do not verify semistability, arithmetic intersection numbers or the analytic limit.

The three pinned PDFs contribute 149 pages to the crosswalk. PixelRAG results rank the Shimura page first for the product query. Neither of the other intended pages ranked in its respective top five. The following observations use direct page text.

* [Moriwaki, page 4](https://arxiv.org/abs/alg-geom/9305005v1) requires semistability on the geometric generic fiber for its nonnegative discriminant. IR42 must check this for the modified bundle and account for the metric contribution.
* [Pasten, page 8](https://arxiv.org/abs/1705.09251v4) states the valuation product bound with exponent 8/3+ε. See also [page 69](https://arxiv.org/abs/1705.09251v4). Taking logs gives the input in IR43 (4).
* [Pasten, page 5](https://arxiv.org/abs/2612.02284v1) sets up the contradiction at scale W/log W. IR43 credits its residue construction, and uses a separate height cost.

The new upstream target is log H ≤ (√(8/3)+1/2+o(1))√(W log W) for H=log c and W=log rad(abc). Even if established this would leave the desired linear bound on H open. The immediate review question is whether the modified bundle gives (2) on both charts without importing the target degree bound. No independent review is recorded.
