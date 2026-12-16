// An orientation error between two assemblies. The old assembly pasted a piece
// of sequence with the wrong orientation, so it prints the reverse complement
// of that piece. The flanks align forward; the piece aligns as a reverse block.

#import "@preview/cetz:0.4.2"

// fill: none keeps the SVG background transparent so it composites over whatever
// the page (or callout) background is, rather than baking in a white box.
#set page(width: auto, height: auto, margin: 10pt, fill: none)
#set text(size: 10pt)

#let W = 0.62
#let comp-map = (A: "T", C: "G", G: "C", T: "A")
#let revcomp(s) = s.clusters().rev().map(b => comp-map.at(b)).join()
#let pal = (
  flank: luma(228),
  seg: rgb("#f6cfa6"),
  var: rgb("#f2a3a3"),
)
#let small(body) = text(size: 7.5pt, body)

// A row of bases whose lower-left corner is at (x, y). fills maps a base index (as a string)
// to a fill colour.
#let bases(seq, x: 0, y: 0, bg: white, fills: (:)) = {
  import cetz.draw: *
  for (i, b) in seq.clusters().enumerate() {
    rect(
      (x + i * W, y),
      (x + (i + 1) * W, y + W),
      fill: fills.at(str(i), default: bg),
      stroke: 0.5pt,
    )
    content((x + (i + 0.5) * W, y + W / 2), raw(b))
  }
}
#let cx(i, x: 0) = x + (i + 0.5) * W

// Lines joining base i of an upper row (at y-top) to base j of a lower row (at y-bot + W).
#let join(pairs, y-top, y-bot, x-top: 0, x-bot: 0, pen: 0.4pt + luma(120)) = {
  import cetz.draw: *
  for (i, j) in pairs {
    line((cx(i, x: x-top), y-top), (cx(j, x: x-bot), y-bot + W), stroke: pen)
  }
}

#cetz.canvas({
  import cetz.draw: *
  let seg = "ACCTG"
  let old = "GGA" + revcomp(seg) + "TTC"
  let new = "GGA" + seg + "TTC"
  let yt = 3.0
  let f(base) = {
    let d = (:)
    for i in range(3, 8) { d.insert(str(i), pal.seg) }
    for (k, v) in base { d.insert(k, v) }
    d
  }
  let o = orange.darken(20%)
  bases(old, y: yt, bg: pal.flank, fills: f(("6": pal.var)))
  bases(new, y: 0, bg: pal.flank, fills: f(("4": pal.var)))
  for i in range(11) {
    content((cx(i), yt + W + 0.22), text(size: 6.5pt, fill: luma(90), str(101 + i)))
    content((cx(i), -0.22), text(size: 6.5pt, fill: luma(90), str(201 + i)))
  }
  join(((0, 0), (1, 1), (2, 2), (8, 8), (9, 9), (10, 10)), yt, 0.45)
  join(range(5).map(k => (3 + k, 7 - k)), yt, 0.45, pen: 0.6pt + o)
  line((3 * W, yt + W + 0.55), (8 * W, yt + W + 0.55), mark: (start: ">"), stroke: 0.8pt + o)
  line((3 * W, W + 0.2), (8 * W, W + 0.2), mark: (end: ">"), stroke: 0.8pt + o)
  line((0, -0.5), (11 * W, -0.5), mark: (end: ">"), stroke: 0.5pt + luma(90))
  content((11 * W + 0.15, -0.5), anchor: "west", text(size: 6.5pt, fill: luma(90))[coordinate])
  content((-0.3, yt + W / 2), anchor: "east", small[old assembly (hg19)])
  content((-0.3, W / 2), anchor: "east", small[new assembly (hg38)])
  content(
    (11 * W + 0.3, yt + W / 2),
    anchor: "west",
    small[piece pasted with orientation −: #raw(revcomp(seg))],
  )
  content((11 * W + 0.3, W / 2), anchor: "west", small[piece pasted with orientation +: #raw(seg)])
})
