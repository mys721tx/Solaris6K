# Solaris6K

## Description

**Solaris6K** is a set of script to derive the orbital parameters of major
bodies from simulated observation data.

The simulated observations are idealized. Every sample above the geometric
horizon is kept. This includes daytime samples. Atmospheric refraction is
ignored.

## Tests

The unit tests run offline. Run them from the repository root:

```
uv run pytest
```

## Commits

`.pre-commit-config.yaml` checks line endings, final newlines, links, and
file names before each commit. It also runs black and ruff. It runs gitlint
on each commit message. gitlint checks the title and the line widths.
Install the hooks once:

```
uv tool install pre-commit
pre-commit install
```

## Author

* [Yishen Miao](https://github.com/mys721tx)

## License

[GNU General Public License, version 3](http://www.gnu.org/licenses/gpl-3.0.html)
