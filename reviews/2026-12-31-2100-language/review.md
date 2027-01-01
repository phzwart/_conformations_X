## Summary

*Compiled with `latexmk -pdf main.tex`, no errors, no undefined references, 14 pages.*

The paper's language was compared against two of the author's current manuscripts, the geometry of mapping paper (`phzwart/design_summary`, `jsr-paper/main.tex`, ab971a6) and the accountable experiments paper (`phzwart/accountable_experiments`, `manuscript/tex/main.tex`, de04efb), by reading their introductions and by measuring both against the paper on sentence length, punctuation, person, connective words, negation and voice. On most measures the paper already sits inside the range the two set: mean sentence length 28.2 words against 28.0 and 33.5, no em-dashes in any of the three, semicolons at 69 per ten thousand words against 43 and 71, no occurrence of however, moreover or furthermore in either the paper or the accountable manuscript. Two structural divergences were clear and are fixed: the contribution was a lettered inline list of noun phrases where both manuscripts use ordinal sentences, and the introduction ended without the section roadmap that both manuscripts close on. Two further divergences are reported rather than edited, because acting on either would have meant writing against the evidence: the count of first-person plural, and the density of negation.

## Action items

- [x] `main.tex:66` **State the contribution as ordinal sentences, not a lettered list.** Both manuscripts name each part in its own sentence ("The protocol we develop has three parts. The first is..."), and neither uses a lettered inline list anywhere. Commit e4195db (F1).
- [x] `main.tex:67` **Close the introduction with a section roadmap.** Both manuscripts end the introduction by saying what each section does; this paper had none, and its cross-references sat inside the contribution list. Commit a991c27 (F2).
- [ ] `general` **Decide whether first-person plural should rise.** The paper carries one instance in 6770 words, 1.5 per ten thousand, against 9.4 in the geometry manuscript and 11.5 in the accountable manuscript. No edit was made: the author's rule keeps method steps impersonal and reserves first person for the authors' own contributions, which is what the paper does, so the gap follows from the rule rather than from a lapse. Inserting pronouns to close a measured gap would be the wrong move (F3).
- [ ] `general` **Leave the negation density as it stands, or decide otherwise.** Negation markers run at 60.6 per ten thousand words against 27.1 and 45.4 in the two manuscripts. The densest instances are load-bearing claims rather than stylistic habit: "No crystal is refined, so no restraint enters the estimate of variability" and "The tests that earn trust are the ones that report nothing when nothing has moved" cannot be put positively without losing the claim. A paper whose subject is what its nulls reject will carry more negation than one about what a geometry delivers (F4).
- [ ] `general` **Three "rather than" constructions, against one and zero in the two manuscripts.** Two of the three were written in the same session as the R-free appendix. Below the level that warrants an edit, recorded so it does not accumulate (F5).

## Feedback

### What the two manuscripts agree on

Both open on what the instruments or experiments do, in plain declarative present tense with a concrete actor from the field, and reach a specific published campaign with its numbers within the first two paragraphs. Both state the governing principle as a short italicised clause after a colon. Both give a paragraph that says where the pieces already exist, field by field, each with its citations. Both close the introduction with a roadmap naming the sections. Neither uses an em-dash, and neither uses however, moreover or furthermore.

### Where first person sits in the author's own work

The two manuscripts use first person in two places and nowhere else: the sentence that says what the paper does ("Here we summarize these relations for a scanned probe, and test each by simulation"; "The protocol we develop has three parts") and the outline inside a framework section ("We first define the claims... Next, we explain... Last, we state..."). The closing roadmap of the introduction is impersonal in both ("Section 2 places the work among..."). The rewritten contribution takes the first of these forms and the new roadmap the third, so the forms now match even though the count does not.

### What was measured

Sentence length, long and short sentence share, em-dashes, semicolons, colons, first-person plural, connective adverbs, comparative constructions, negation markers, relative clauses and passive voice, on prose extracted from all three sources with figures, tables, math and citation commands stripped. The paper sits inside the range the two manuscripts set on every measure except first person and negation, both discussed above.
