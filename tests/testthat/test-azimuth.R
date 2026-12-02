test_that("Azimuth annotations and coordinates follow cell barcodes across layers", {
  skip_if_not_installed("Azimuth")
  skip_if_not("local_mocked_bindings" %in% getNamespaceExports("testthat"))
  withr::local_options(list(Seurat.object.assay.version = "v5"))

  cells <- paste0("cell", 1:4)
  counts <- matrix(1:12, nrow = 3, dimnames = list(paste0("gene", 1:3), cells))
  counts <- SeuratObject::as.sparse(counts)
  seu <- SeuratObject::CreateSeuratObject(counts = counts)
  seu[["RNA"]] <- split(seu[["RNA"]], f = c("first", "first", "second", "second"))
  seu[["SCT"]] <- suppressWarnings(Seurat::CreateSCTAssayObject(counts = counts * 10))
  original_layers <- SeuratObject::Layers(seu[["RNA"]])
  query_cells <- cells[c(2, 4)]

  testthat::local_mocked_bindings(
    RunAzimuth = function(query, reference, assay, do.adt, umap.name, verbose) {
      expect_identical(reference, "bonemarrowref")
      expect_identical(assay, "RNA")
      expect_false(do.adt)
      expect_false(verbose)
      expect_identical(colnames(query), query_cells)
      query_counts <- SeuratObject::LayerData(query, assay = assay, layer = "counts")
      expect_equal(as.matrix(query_counts), as.matrix(counts[, query_cells]))

      reversed <- rev(colnames(query))
      mapped <- SeuratObject::CreateSeuratObject(query_counts[, reversed])
      mapped$predicted.celltype.l1 <- paste0("type_", reversed)
      mapped$mapping.score <- match(reversed, cells) / 10
      xy <- cbind(UMAP_1 = match(reversed, cells), UMAP_2 = 0)
      rownames(xy) <- reversed
      mapped[[umap.name]] <- SeuratObject::CreateDimReducObject(
        embeddings = xy, key = "UMAP_", assay = assay
      )
      mapped
    },
    .package = "Azimuth"
  )

  result <- add_azimuth(seu, assay = "SCT", cells = rev(query_cells), verbose = FALSE)
  expect_identical(SeuratObject::Layers(result[["RNA"]]), original_layers)
  expect_identical(
    result$AZ_SCT_predicted.celltype.l1,
    setNames(c(NA, "type_cell2", NA, "type_cell4"), cells)
  )
  expect_equal(result$AZ_SCT_mapping.score, setNames(c(NA, 0.2, NA, 0.4), cells))
  projected <- result[["azimuth.SCT.umap"]]
  expect_identical(SeuratObject::DefaultAssay(projected), "SCT")
  xy <- SeuratObject::Embeddings(projected)
  expect_identical(rownames(xy), query_cells)
  expect_identical(colnames(xy), c("AZSCT_1", "AZSCT_2"))
  expect_equal(unname(xy[, 1]), c(2, 4))

  overlapping <- seu
  duplicated <- overlapping[["RNA"]]
  SeuratObject::LayerData(duplicated, layer = "counts.extra") <- counts[, query_cells]
  overlapping[["RNA"]] <- duplicated
  expect_error(
    add_azimuth(overlapping, assay = "SCT", cells = query_cells, verbose = FALSE),
    "duplicated or missing across the counts layers"
  )

  complete <- seu[["RNA"]]
  SeuratObject::LayerData(complete, layer = "counts") <- counts
  seu[["RNA"]] <- complete
  result <- add_azimuth(seu, assay = "SCT", cells = query_cells, verbose = FALSE)
  expect_identical(SeuratObject::Layers(result[["RNA"]]), c(original_layers, "counts"))
})
