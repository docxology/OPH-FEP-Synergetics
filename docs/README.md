# OPH-FEP-Synergetics documentation

Start with the question you want to answer. The executable registry supplies each verdict, its domain, its three programme readings and the values checked by its probe.

| Question | Start here | What to look for |
| --- | --- | --- |
| What is the argument of the paper? | [Manuscript reading guide](manuscript/README.md) · [Current PDF](../output/pdf/OPH-FEP-Synergetics_combined.pdf) | The graphical abstract introduces the strict and quiet services, matched readers and finite control models. The main text develops the model and the supplements give extended proofs. |
| Which claims compare my two programmes? | [Correspondence registry](CORRESPONDENCES.md) | Select a scope. Each key opens a detailed claim and its executable implementation. |
| Where is a claim argued or illustrated? | [Concordance](CONCORDANCE.md) | Find the key in the chapter index, or look up a figure, table or formal statement. |
| What assumptions enter a result? | [Scope and assumptions](SCOPE.md) | Check the graph or shell, law, observation and reference distribution. |
| How can I reproduce a result? | [Reader-risk walkthrough](VERIFICATION.md#replay-a-reader-comparison) · [Complete verification guide](VERIFICATION.md) | Match the reported values under the stated inputs, then inspect the control. |
| Where did a number or term come from? | [Bound manuscript values](MANUSCRIPT_VALUES.md) · [Ontology concordance](manuscript/90_ontology_concordance.md) | Trace a computed value to its source or compare programme-specific meanings of a term. |
| Which upstream text was used? | [Provenance](PROVENANCE.md) · [Source register](../data/sources.json) | Each cited identifier has a revision, source location and role. |
| How do I regenerate the paper? | [Render the manuscript](VERIFICATION.md#render-the-manuscript) | Follow the project and Template commands, then inspect the PDF and its validation report. |

## From code to paper

| Stage | Authoritative input | Result |
| --- | --- | --- |
| Define a finite model | [Carrier, repair, inference and controls](../src/oph_fep_synergetics/core/) · [Geometry](../src/oph_fep_synergetics/geometry/) | Reusable calculations for specified preparations and measurements |
| Test a comparison | [Registry](../src/oph_fep_synergetics/analysis/registry.py) | A key, claim, scope, status and probe that returns measurements |
| Bind a numerical statement | [Manuscript values](../src/oph_fep_synergetics/manuscript_variables/values.py) | A value, its source and the token used in manuscript prose |
| Generate the reference guides | [Documentation generator](../scripts/render_docs.py) | The registry, value table, cross-reference concordance and terminology supplement |
| Render the paper | [Manuscript sources](manuscript/README.md) · [Figure builders](../scripts/make_figures.py) · [Build script](../scripts/build.py) | A checked, tagged PDF with resolved captions and references |

For a concrete route through the stages, start with the [finite reader experiment](../src/oph_fep_synergetics/core/reciprocal_observers.py), open its [measured result](CORRESPONDENCES.md#fresh-pair-reader-risk), and read the [Reciprocal Seam and federation chapter](manuscript/07_03_candidate_laws.md). The [archives and citation](../README.md#read-build-and-cite) identify the published edition and Git source.

## API reference

- [API reference](api/README.md) — generated module and entry-point index in [api/index.md](api/index.md).
