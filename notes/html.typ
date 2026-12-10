// HTML version of the notes: one page per chapter, with interactive
// illustrations (html/widgets.js) and folded solutions. Build with `make html`
// (see README.md); this uses the experimental HTML and bundle exports of Typst.

#import "template.typ": *

#let book-title = "Lecture notes in Numerical Analysis"
#let pdf-url = "https://urbain.vaes.uk/static/teaching/numerical_analysis_nyu/build/notes/"

// Chapters in the HTML version: (file, chapter number, title)
#let chapters = (
  (file: "roundoff", number: 1, title: "Floating point arithmetic"),
)

#let navigation(current) = html.header(class: "site-header", {
  html.a(class: "book-title", href: "index.html", book-title)
  html.nav(class: "chapters", {
    for c in chapters {
      html.a(href: c.file + ".html", class: if c.file == current { "current" } else { "" },
        [#c.number. #c.title])
    }
    html.a(href: pdf-url + if current in chapters.map(c => c.file) { current } else { "main" } + ".pdf",
      class: "pdf-link")[PDF]
  })
  html.elem("button", attrs: (class: "theme-toggle", type: "button", title: "Dark or light theme",
    "aria-label": "Toggle dark mode"))[◐]
})

#let page(file, title, body) = document(file + ".html", title: title, {
  html.elem("link", attrs: (rel: "stylesheet", href: "fonts.css"))
  html.elem("link", attrs: (rel: "stylesheet", href: "notes.css"))
  navigation(file)
  html.main(body)
  html.elem("script", attrs: (src: "widgets.js"))
})

#show: book-html

#page("index", book-title, {
  html.h1(class: "book-title")[#book-title]
  html.p(class: "author")[Urbain Vaes]
  [This is the HTML version of the lecture notes, with interactive illustrations
    and solutions that can be unfolded.
    It is still in progress: at the moment, only the first chapter is available.
    The complete notes are available as a #link(pdf-url + "main.pdf")[PDF].]
  html.ol(class: "chapter-list", for c in chapters {
    html.li(html.a(href: c.file + ".html", c.title))
  })
})

#set heading(numbering: "1.1")
#for c in chapters {
  page(c.file, c.title, {
    matter.update("main")
    counter(heading).update(c.number - 1)
    include "mainmatter/" + c.file + ".typ"
  })
}

#page("bibliography", "Bibliography", references-html())

#asset("notes.css", read("html/notes.css"))
#asset("widgets.js", read("html/widgets.js"))
