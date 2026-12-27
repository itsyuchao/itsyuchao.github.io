# itsyuchao.github.io

Personal website: plain Jekyll with the [Minimal theme](https://github.com/pages-themes/minimal), published by GitHub Pages from `master`.

## Edit

| To change | Edit |
|---|---|
| Home, Misc | `index.md`, `misc.md` |
| Research, Tools entries | `_data/research.yml`, `_data/tools.yml` |
| Figures | add to `assets/img/research/`, then set `image: file-name.png` in the entry |
| CV | replace `assets/pdfs/cv_yuchao-wang.pdf` (and the old-name copy, `CV_Yuchao Wang.pdf`) |
| Sidebar | `_layouts/default.html` |
| Colors, text sizes | `assets/css/style.scss` |
| Page width | `_sass/jekyll-theme-minimal.scss` |

In Markdown, a heading is a topic, a paragraph is normal text, and a `-` list is small gray details.

To write a post, add `_posts/YYYY-MM-DD-short-title.md` starting with:

```yaml
---
layout: post
title: My title
author: Yuchao Wang
---
```

It appears at `/YYYY/MM/DD/short-title.html`. Link to it from any page.

## Preview

Needs Ruby 3.x.

```sh
bundle install
bundle exec jekyll serve --livereload
```

Then open <http://localhost:4000>.

## License

Content is all rights reserved, code is MIT, published figures are under their publishers' terms, and the original Minimal theme is CC0. See [LICENSE](LICENSE).
