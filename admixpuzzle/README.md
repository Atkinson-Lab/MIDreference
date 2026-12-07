# admixpuzzle

**Population-agnostic ADMIXTURE plots.**

`admixpuzzle` orders samples by their ancestry proportions, not by population label, so the
ADMIXTURE plot becomes a continuous gradient of ancestry. Below the bars, it draws one line per
user-assigned population with a tick for each of its samples. This shows how each population is
spread along the genetic gradient.

## Why use admixpuzzle

ADMIXTURE plots usually group samples by their assigned population label. This hides variation
within each population and overlap between populations, and can give a false impression that each
population is genetically homogeneous.

`admixpuzzle` orders samples with a standard logic using only the ancestry proportions. This allows you to
check your population labels against the genetic data:

- Are the populations distinct, or do they overlap?
- Is there structure within a population? Should it be split into several populations? ..etc

**Population-based ADMIXTURE plot**

![](admixpuzzle/man/figures/oldADMIXTURE.png)



**Population-agnostic ADMIXTURE plot (`admixpuzzle`)**

![](admixpuzzle/man/figures/admixture_K6.png)

## How admixpuzzle works

Think of analyzed samples as pieces of a jigsaw puzzle, `admixpuzzle` solves it the way you would solve
a puzzle: start with an edge piece, keep adding the pieces that fit best, and leave the background
(the sky) for last.

## Install

```r
install.packages("remotes")
remotes::install_github("Atkinson-Lab/MIDreference/admixpuzzle", subdir = "admixpuzzle")
```

The dependencies (`ggplot2`, `jsonlite`) are installed automatically.

## Cite

<TODO>

## Use

```r
library(admixpuzzle)

admixture_figure(
  q_file      = "data/allcohorts_random.6.Q",
  k           = 6,
  populations = "data/allcohorts_random.regions.tsv",
  out_dir     = "figures",
  pop_order   = c("SWAsia", "ECEurope", "SEurope", "NArab",
                  "ArabPen", "NAfrica", "CAfrica", "EAfrica", "WAfrica")
)
#> Wrote: figures/admixture_K6.png, figures/admixture_K6.html
```

### Required inputs

| Argument | Description |
|---|---|
| `q_file` | ADMIXTURE Q file for this K |
| `k` | Number of components; must match the number of columns in the Q file |
| `populations` | Tab-separated file with a header line and three columns: FID, IID, population |

### Optional inputs

| Argument | Default | Description |
|---|---|---|
| `fam` | `<prefix>.fam` | PLINK `.fam` file, in the same sample order as the Q file. `<prefix>` is `q_file` without `.<k>.Q` |
| `out_dir` | `"."` | Output folder |
| `pop_order` | `NULL` | Top-to-bottom order of the population lines. `NULL` orders them by where their samples sit in the plot |
| `colors` | built-in palette | Component colors, named `V1`…`Vk` |
| `name` | `"admixture_K<k>"` | Output file name stem |
| `device` | `"png"` | Static figure format(s), e.g. `c("png", "pdf")` |
| `width`, `height`, `dpi` | `9`, `6`, `300` | Static figure size (inches) and resolution |
| `spacing` | `0.2` | Vertical gap between population lines (bar height = 1) |
| `label_size` | `5` | Population label text size |

### Outputs

- **`<name>.png`** (and any other format in `device`): the static figure.
- **`<name>.html`**: an interactive version that works offline. Hover over a bar, or over a sample's
  tick below the bars, to see its IID, FID, population and ancestry proportions. Use the zoom buttons
  (or the `-`, `+` and `0` keys) to zoom out, zoom in or fit all samples in the window, and the ←/→
  keys to step one sample at a time.

`admixture_figure()` also returns, invisibly, the ggplot object (`plot`), the computed ordering
(`layout`) and the paths of the files written (`files`).

### Step by step

```r
x   <- read_admixture("data/allcohorts_random.6.Q", k = 6,
                      populations = "data/allcohorts_random.regions.tsv")
lay <- admixture_layout(x, pop_order = NULL)   # component and sample order
p   <- plot_admixture(lay)                     # a ggplot you can customize
admixture_html(lay, "figures/admixture_K6.html")
```
