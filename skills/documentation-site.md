# Documentation site

The docs are a Material for MkDocs site built from `docs/` and configured in `mkdocs.yml`. CI
builds with `--strict`, so a broken reference, a missing nav target, or a disallowed tag fails CI.

## Building locally

- **Fetch the figures before building the docs: `pixi r invoke pfig`.** Figures are stored on
  GitHub, not in the repo, and the site won't build without them. Run `pfig` again after pulling
  changes that add figures.
- Then run `pixi r invoke serve-docs` (strict, like CI) or `pixi r mkdocs build --strict`.
  `pixi r invoke sdocs` runs `pfig` and then serves the docs in one step.

## Who edits `docs/`

- **AI agents do not edit prose in `docs/`.** It is human-written. When a code change should
  change what a page says (new expected values, new figures), propose the edit in general terms to a human
  instead of making it. Specs and plans never go in `docs/` (see [workflow.md](workflow.md)).

## Analysis pages carry a technique tag

- Each page under `docs/Analysis` has at most one front-matter `tags:` entry naming its main
  technique. `docs/Analysis/Index_of_Techniques.md` lists pages grouped by tag. Overview pages and
  other pages not about a technique stay untagged.
- Tags must come from `tags_allowed` in `mkdocs.yml`. A tag outside that list (including a typo)
  fails the strict build. A *missing* tag fails nothing, so an untagged page silently drops out of
  the index. For a new technique, extend `tags_allowed` first.

## `.nav.yml` rest-patterns are bare strings

In mkdocs-awesome-nav `.nav.yml` files, write `- "*"`, never `- glob: "*"`. The one-key mapping is
parsed as a link titled "glob" pointing at a page named `*`, which fails `--strict`. The mapping
form is valid only when it also carries options such as `sort:` or `ignore:`.

## Embedding Plotly figures

Use the `plotly_embed` macro (`docs_macros/macros.py`):
`{{ plotly_embed("path/plot.html", id="unique-id") }}`, with an `id` unique within the page.
Don't wrap Plotly iframes in GLightbox; they render black.

## Parquet tables for the docs

Write docs-facing parquet tables with zstd compression and byte-stream-split floats. Use
`write_parquet_table(..., compression="zstd", byte_stream_split_columns=float_column_names(table))`
from `mecfs_bio/build_system/task/dataframe_output.py`, or
`ParquetOutFormat(ParquetWriteOptions(byte_stream_split_floats=True))` where a Task takes an
`OutFormat`. Don't call `pl.DataFrame.write_parquet` directly for these.

## Mathematical statements

The section describes how to represent mathematical statements in docs.  Recall that docs are human written, so the main use of this skill section is answering the user 's questions on how to write mathematical docs.

Use Material admonitions. Definitions, propositions, theorems, lemmas and corollaries
share one counter per page. Their optional labels start with `def-`, `prop-`, `thm-`,
`lem-` and `cor-`, respectively. End the quoted title with a space and the label,
or put just the label in quotes. Use letters, digits, hyphens and underscores in the
name, starting with a letter or digit.

```markdown
See [#prop-positive].

!!! definition "Square #def-square"

    A square is a number of the form $x^2$ for real $x$.

!!! proposition "Nonnegativity #prop-positive"

    Every square is nonnegative.

??? proof

    By [#def-square], the two factors have the same sign or are both zero.
```

Use `!!! proof` for a visible proof, `??? proof` for a collapsed proof or `???+ proof`
for one that starts open. Proofs are unnumbered and get an automatic end mark.
References work in either direction on the same page. Duplicate labels and unresolved
references fail the build. Use square brackets for references because BibTeX handles
at-sign citations, and avoid braces around labels because Jinja treats them as comments.
