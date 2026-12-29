# House style

Every write-up outside archive/ follows the same rules, so that a reader who is not an expert can follow it. They match the rules of Puckett_Math.

## Typesetting

- **One typeface:** Newsreader, in black on white.
- **Three kinds of emphasis only:** size for headings, *italics* for names and asides, and **bold** for the key statements.
- No colors, boxes, rules or code fonts in the text. Figures may use color. Math is typeset with KaTeX.
- To build the PDF of a write-up, run python tools/render.py path/to/FILE.md, which writes FILE.pdf next to it. python tools/render.py --all rebuilds everything outside archive/ and papers/. It needs Edge or Chrome.

## Writing

1. **Open with the answer.** A title that says what is true, a status line in italics, and then **In one sentence.**
2. **State the question**, defining every measure before using it.
3. **Give the evidence with its size**, its uncertainty and what chance would give.
4. **Say what was fixed in advance** and what was found while looking.
5. **Report failures** in the same place and the same detail as successes.
6. **Be honest about scope.** Say what is not shown, what was known before, and who has checked the work.
7. **Credit AI help.**
