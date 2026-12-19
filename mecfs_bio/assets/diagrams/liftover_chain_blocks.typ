// One forward chain with two ungapped blocks. Source bases in the gap between
// the blocks align to nothing in the destination, so a variant there cannot be
// lifted; a variant inside a block maps straight down.

#import "@preview/cetz:0.4.2"

// fill: none keeps the SVG background transparent so it composites over whatever
// the page (or callout) background is, rather than baking in a white box.
#set page(width: auto, height: auto, margin: 10pt, fill: none)
#set text(size: 10pt)

#let pal = (
  var: rgb("#f2a3a3"),
  hit: rgb("#a7c8f2"),
)
#let small(body) = text(size: 7.5pt, body)

#cetz.canvas({
  import cetz.draw: *
  let u = 0.55
  let ys = 2.4
  let yd = 0.0
  let h = 0.35
  // Axes.
  line((0, ys + h / 2), (13 * u, ys + h / 2), stroke: 0.6pt + luma(150))
  line((0, yd + h / 2), (13 * u, yd + h / 2), stroke: 0.6pt + luma(150))
  content((-0.2, ys + h / 2), anchor: "east", small[source])
  content((-0.2, yd + h / 2), anchor: "east", small[destination])
  // Blocks: source [1,5) and [7,11); destination [1,5) and [5,9).
  let blocks = (((1, 5), (1, 5)), ((7, 11), (5, 9)))
  for ((s0, s1), (d0, d1)) in blocks {
    line(
      (s0 * u, ys),
      (s1 * u, ys),
      (d1 * u, yd + h),
      (d0 * u, yd + h),
      close: true,
      fill: pal.hit.lighten(60%),
      stroke: none,
    )
    rect((s0 * u, ys), (s1 * u, ys + h), fill: pal.hit, stroke: 0.5pt)
    rect((d0 * u, yd), (d1 * u, yd + h), fill: pal.hit, stroke: 0.5pt)
  }
  content((3 * u, ys + h + 0.25), small[block 1])
  content((9 * u, ys + h + 0.25), small[block 2])
  // Variants.
  let mark-var(x0, x1, label, label-x) = {
    rect((x0 * u, ys - 0.05), (x1 * u, ys + h + 0.05), fill: pal.var, stroke: 0.6pt)
    content((label-x * u, ys - 0.38), align(center, text(size: 5.25pt, label)))
  }
  mark-var(3.1, 3.5, [mapped \ variant], 2.15)
  line(
    (3.3 * u, ys - 0.05),
    (3.3 * u, yd + h + 0.05),
    mark: (end: ">"),
    stroke: 0.6pt + red.darken(30%),
  )
  mark-var(5.7, 6.1, [unmapped \ variant], 5.85)
})
