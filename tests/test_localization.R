# SPDX-License-Identifier: AGPL-3.0-only
register_test("localization: nested significant rectangles keep only minimal", function() {
  rectangles <- rbind(c(0, 0, 1, 1), c(.2, .2, .8, .8), c(.3, .3, .7, .7))
  minimal <- beta_tree_minimal_rectangles(rectangles)
  expect_equal(minimal, matrix(c(.3, .3, .7, .7), nrow = 1L))
})

register_test("localization: disjoint significant regions are retained", function() {
  rectangles <- rbind(c(0, 0, .2, .2), c(.8, .8, 1, 1))
  expect_equal(beta_tree_minimal_rectangles(rectangles), rectangles)
})

register_test("localization: identical rectangles follow legacy unique convention", function() {
  rectangles <- rbind(c(.1, .2, .6, .7), c(.1, .2, .6, .7))
  # The localized experiment helper calls unique() before containment filtering.
  minimal <- beta_tree_minimal_rectangles(rectangles)
  expect_true(nrow(minimal) == 1L)
  expect_equal(minimal[1L, ], rectangles[1L, ])
  target <- c(xmin = .2, xmax = .4, ymin = .3, ymax = .5)
  expect_equal(beta_tree_rectangle_union_area(rectangles),
               beta_tree_rectangle_union_area(minimal))
  expect_equal(beta_tree_localization_metrics(rectangles, target),
               beta_tree_localization_metrics(minimal, target))
})

register_test("localization: empty region matrix is preserved", function() {
  empty <- matrix(numeric(), nrow = 0L, ncol = 4L)
  expect_true(identical(dim(beta_tree_minimal_rectangles(empty)), c(0L, 4L)))
})

register_test("localization: clipping handles outside and infinite boundaries", function() {
  rectangles <- rbind(c(-Inf, -.2, .5, .5), c(.8, .8, 1.2, 1.2),
                      c(2, 2, 3, 3), c(.2, .2, .2, .8))
  clipped <- beta_tree_clip_rectangles(rectangles)
  expect_equal(clipped, rbind(c(0, 0, .5, .5), c(.8, .8, 1, 1)))
})

register_test("localization: union area for identical, disjoint, and partial overlap", function() {
  same <- rbind(c(0, 0, .5, .5), c(0, 0, .5, .5))
  disjoint <- rbind(c(0, 0, .2, .2), c(.8, .8, 1, 1))
  overlap <- rbind(c(0, 0, 1, .5), c(.5, 0, 1, .5))
  expect_true(abs(beta_tree_rectangle_union_area(same) - .25) < 1e-14)
  expect_true(abs(beta_tree_rectangle_union_area(disjoint) - .08) < 1e-14)
  expect_true(abs(beta_tree_rectangle_union_area(overlap) - .5) < 1e-14)
})

register_test("localization: precision, recall, and IoU match hand calculation", function() {
  detected <- rbind(c(0, 0, 1, .5), c(.5, 0, 1, .5))
  target <- c(xmin = .25, xmax = .75, ymin = 0, ymax = .5)
  metrics <- beta_tree_localization_metrics(detected, target)
  expect_true(abs(metrics["area_detected"] - .5) < 1e-14)
  expect_true(abs(metrics["intersection_area"] - .25) < 1e-14)
  expect_true(abs(metrics["precision"] - .5) < 1e-14)
  expect_true(metrics["recall"] == 1)
  expect_true(abs(metrics["IoU"] - .5) < 1e-14)
})

register_test("localization: empty detections produce NA precision and zero recall/IoU", function() {
  empty <- matrix(numeric(), nrow = 0L, ncol = 4L)
  m <- beta_tree_localization_metrics(empty,
      c(xmin = .2, xmax = .4, ymin = .2, ymax = .4))
  expect_true(is.na(m["precision"]) && m["recall"] == 0 && m["IoU"] == 0)
})

register_test("localization: arbitrary data are not automatically clipped", function() {
  X <- cbind(seq(2, 3, length.out = 32L), seq(4, 5, length.out = 32L))
  fit <- beta_tree_gof_fit(X, uniform_square_probability, alpha = .05)
  expect_true(any(fit$node_table$lower1 > 1 | fit$node_table$upper1 > 1, na.rm = TRUE))
})

