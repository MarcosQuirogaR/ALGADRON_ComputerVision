#let make-venue(venue, publisher) = {
  box(venue)
  h(1fr)
  box(publisher)
  v(2pt)
  line(length: 100%)
  v(5pt)
}

// Typographic stand-in for a journal masthead, kept as a fallback for a clean
// checkout that has not supplied the journal's own logo artwork.
#let venue-wordmark(name, tagline: none) = {
  set text(font: ("Palatino Linotype", "TeX Gyre Pagella"))
  stack(
    spacing: 2pt,
    text(17pt, weight: "bold", style: "italic", name),
    if tagline != none { text(7.5pt, fill: rgb("#555555"), tagline) },
  )
}

#let template(
  title: [],
  authors: (),
  date: [],
  doi: "",
  volume: "18",
  issue: "x",
  keywords: (),
  abstract: [],
  // Matches the placement in MDPI's own manuscript template: the journal
  // wordmark sits top-left of the first page, with the publisher mark to its
  // right (see make-venue below).
  venue: image("figures/remotesensing-logo.png", height: 1.05cm),
  venue-abbrv: [_Remote Sens._],
  venue-link: "https://www.mdpi.com/journal/remotesensing",
  publisher: image("mdpi.svg", height: 1.2cm),
  paper-type: [Article],
  details: auto,
  body,
) = {
  set page(
    paper: "a4",
    margin: (top: 1.9cm, bottom: 1.1in, x: 1.6cm),
    header: context {
      let page_num = counter(page).get().first()
      if page_num > 1 {
        set text(8.5pt, fill: rgb("#555555"))
        let total_pages = counter(page).final().first()
        grid(
          columns: (1fr, auto),
          [#venue-abbrv *#date.year*, #volume, #issue FOR PEER REVIEW], [#page_num of #total_pages],
        )
        v(-6pt)
        line(length: 100%, stroke: 0.5pt + rgb("#a0a0a0"))
      }
    },
    footer: {
      set text(8pt)
      v(1fr)
      line(length: 100%, stroke: 0.5pt)
      v(5pt)
      [#venue-abbrv *#date.year*, #date.day, #date.month. ]
      link("https://doi.org/" + doi)
      h(1fr)
      link(venue-link)
      v(0.75cm)
    },
  )

  set text(10pt, font: ("Palatino Linotype", "TeX Gyre Pagella"))
  set list(indent: 8pt)
  show heading: set block(below: 8pt)

  make-venue(venue, publisher)

  emph(paper-type)
  v(-4pt)
  strong({
    block(text(18pt, title))
    v(4pt)
    authors.enumerate().map(((i, author)) => {
      let marker = str(i + 1) + if author.at("corresponding", default: false) { ",*" } else { "" }
      author.name + [ ] + super[#marker]
    }).join(", ")
  })

  let details = [
    #set text(7pt)
    #set par(leading: 7pt)
    #set par(spacing: 18pt)
    *Citation:* #{ authors.map(author => author.name).join("; ") }.
    #title.
    #venue-abbrv
    *#date.year,* #date.day, #date.month.
    #link("https://doi.org/" + doi)
    #details
  ]

  show: body => grid(
    columns: (120pt, 1fr),
    column-gutter: 10pt,
    align(bottom, details), body,
  )

  set par(justify: true)
  text(9pt)[
    #for (i, author) in authors.enumerate() [
      #super[#{ i + 1 }]
      #{ author.institution };
      #link("mailto:" + author.mail) \
    ]

    #v(8pt)
    *Abstract:* #abstract

    *Keywords:* #{ keywords.join("; ") }.
  ]

  v(5pt)
  line(length: 100%, stroke: 0.5pt)
  v(0pt)

  show figure: align.with(center)
  show figure: set text(8pt)
  show figure.caption: pad.with(x: 10%)

  body
}
