#import "template.typ": *
#import "tags.typ": *
#show: note.with(
  title: "csm-tensors",
  subtitle: [Scope, conventions, decisions, and change log · started 2026-09-30],
)

This is the single developer document for `csm-tensors`. Compile it from the repository root with
`typst compile --root . notes/csm_tensors.typ`; the chapter lives in `notes/design.typ` and is not
compiled on its own. The layout follows `element-driver/notes`, and `template.typ` is a copy of the
one there.

- @ch-design covers what the library is for, its conventions and formulas, its decisions (T1, T2,
  ...), known issues, where the code came from, and the change log.

Decisions of the other repositories are cited with their own prefixes: D1, D2, ... for
`element-driver` (`element-driver/notes/design.typ`) and F1, F2, ... for `fumat`
(`fumat/notes/architecture.typ`).

*Tags.*
#resolved decided or done;
#proposed designed but not agreed;
#open-tag not yet decided;
#blocker must be fixed before the repositories are pushed;
#debt style or structure, not correctness.

#outline(depth: 2, indent: auto)

#pagebreak()
= Design of `csm-tensors` <ch-design>
#[
  #set heading(offset: 1)
  #include "design.typ"
]
