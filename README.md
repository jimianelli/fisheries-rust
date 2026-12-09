# Rust for fisheries models

[Open the wiki](https://github.com/jimianelli/fisheries-rust/wiki) · [Development tracker](https://github.com/jimianelli/fisheries-rust/wiki/Development-tracker) · [Working in Rust](https://github.com/jimianelli/fisheries-rust/wiki/Working-in-Rust)

The private wiki brings together [sdmRust](https://github.com/jimianelli/fisheries-rust/wiki/sdmRust) for spatial survey indices, [RuSSt](https://github.com/jimianelli/fisheries-rust/wiki/RuSSt) for Stock Synthesis assessments, and [pRUStAM](https://github.com/jimianelli/fisheries-rust/wiki/pRUStAM) for the eastern Bering Sea pollock assessment. Each project page identifies the revision reviewed, the comparison model, the quantities checked, and an example to run.

## Project catalog

[Open the catalog](https://jimianelli.github.io/fisheries-rust/). It links to public project documentation and worked examples. The wiki remains the place for detailed development notes.

Edit the entries in `catalog/index.qmd`. To rebuild and preview the self-contained page:

```sh
quarto render catalog
cp catalog/_site/index.html index.html
open index.html
```

GitHub Pages serves the root `index.html` from `main`. Commit the Quarto sources and generated HTML together when publishing an update.

## Refresh the development tracker

The tracker's activity links always open the current GitHub records. To publish a new dated snapshot of commits, open work, and releases, use Python 3, Git, and a GitHub CLI session with read access to the three projects and write access to this wiki.

Clone the two repositories alongside each other once.

```sh
gh repo clone jimianelli/fisheries-rust
git clone https://github.com/jimianelli/fisheries-rust.wiki.git
```

From the parent directory, refresh and review the change.

```sh
git -C fisheries-rust pull --ff-only
git -C fisheries-rust.wiki pull --ff-only
python3 fisheries-rust/scripts/refresh_tracker.py fisheries-rust.wiki
git -C fisheries-rust.wiki diff -- Development-tracker.md
```

To publish the reviewed change, run the following commands.

```sh
git -C fisheries-rust.wiki add Development-tracker.md
git -C fisheries-rust.wiki commit -m "Refresh project activity"
git -C fisheries-rust.wiki push
```

Edit the scientific summaries directly in the Wiki tab. When reviewing new results, update the project page's review date, pinned evidence, and comparison link together. GitHub keeps the previous versions in each page's history.
