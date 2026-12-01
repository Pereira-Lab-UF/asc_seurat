# Trajectory Inference Module - Server

Trajectory Inference Module - Server

## Usage

``` r
mod_trajectory_server(
  id,
  seurat_obj_single = NULL,
  seurat_obj_multi = NULL,
  seurat_obj_demo = NULL
)
```

## Arguments

- id:

  Module namespace ID.

- seurat_obj_single:

  Optional reactive returning the clustered Seurat object from the
  Single Sample tab.

- seurat_obj_multi:

  Optional reactive returning the clustered Seurat object from the
  Integration tab.

- seurat_obj_demo:

  Optional reactive returning the clustered Seurat object from the Demo
  tab.
