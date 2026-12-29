# AI-contribution disclosure (draft, for the submitting authors to complete)

**Who did what**

| Work | Done by |
|---|---|
| Research questions, analysis plans, frozen (hashed) test plans | Claude (Anthropic), an AI system, working autonomously at the request of the human principal investigator |
| All code (Python; a second program in JavaScript), all statistical analyses, all figures and tables | Claude |
| Literature searches, prior-art assessment, DOI checks against Crossref | Claude |
| Manuscript text, cover letter draft, this disclosure | Claude |
| Two external audits of the archive | A third party (first audit, `09_Statistical_Audits/external_audit/`) and another AI system, ChatGPT (third audit, `00_NEXT_AUDIT/`), both supplied by the human investigator. Both were answered point by point; neither was treated as an authority |
| Direction of the project, decisions to continue, final responsibility | The human principal investigator (**name to be added**) |

**What no human has yet done.** No human has re-run the code, checked the statistics, read the manuscript for scientific accuracy, or confirmed the literature assessment. Every "independent" check in the archive was made by an AI. The second program, written in another language from the claims rather than the code, was also written by Claude. The ChatGPT audit reused this archive's tables. Neither is independent replication in the usual sense (see `DISCOVERY_AND_ORIGINALITY_LEDGER.md`).

**Data.** Only public genome assemblies, annotations, alignments and trees were used (sources and dates in `05_Data_and_Provenance/PROVENANCE.md`). No new samples, people or animals.

**Authorship.** Journals do not accept an AI system as an author (for example, the COPE position and the policies of Nature, Science, Cell Press and the Oxford and CSHL journals; check the target journal's current policy). A human author must:
- take responsibility for every claim;
- disclose Claude's role in the Methods or acknowledgements in the form the journal asks;
- confirm that they have checked the work to the standard they would apply to a student's or collaborator's analysis.

**Suggested wording for the manuscript.** *"The analyses, code, figures and first draft of the text were produced by Claude (Anthropic), an AI system, working on public data under the direction of [name]. [Name(s)] checked [list what was checked] and take responsibility for the content. Two audits of the analysis archive were obtained, one from another AI system; they and our responses are included in the supplementary archive."*
