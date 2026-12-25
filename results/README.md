# Generated results

Each paper run creates its own directory.

| File | Contents |
|---|---|
| `config_used.json` | Effective case, sampling and output configuration |
| `metrics.json` | Stage errors, final stage, reference count, grid and tube settings, and applicable Example 5 diagnostics |
| `frequency_bounds.json` | Selected ranges for each layer and available target frequencies |
| `sketching.json` | Matrix dimensions and sketch statistics |
| `runtime.txt` | Stage timings, total solve time, elapsed time and final error |

The Eulerian solver keeps its own results directory next to its scripts.
Generated directories are ignored by Git.
