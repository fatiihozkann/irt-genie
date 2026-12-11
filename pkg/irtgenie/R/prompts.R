#' Build Continuum-Stratified Prompt for In-Silico Item Generation
#'
#' Generates structured system and user prompts instructing a large language
#' model to author Likert assessment items stratified across low, moderate,
#' and high latent trait intensity tiers.
#'
#' @param construct_name Character name of the target construct or facet.
#' @param attributes Character vector of facet/attribute descriptors.
#' @param items_per_tier Integer number of items to request per continuum tier (default 8).
#' @param existing_items Optional character vector of previously generated items to avoid repeating.
#' @return A list of length 3 (one prompt specification per tier: `low_theta`,
#'   `mid_theta`, `high_theta`), each containing `tier`, `system_prompt`, and `user_prompt`.
#' @export
#' @examples
#' prompts <- build_continuum_stratified_prompt(
#'   construct_name = "Extraversion",
#'   attributes = c("friendly", "positive", "assertive", "energetic"),
#'   items_per_tier = 6
#' )
#' names(prompts)
build_continuum_stratified_prompt <- function(construct_name,
                                              attributes,
                                              items_per_tier = 8L,
                                              existing_items = character(0)) {
  sys_prompt <- paste(
    "You are an expert psychometrician specializing in Item Response Theory (Samejima's Graded Response Model).",
    "Your task is to write crisp 5-point Likert items targeting a specific trait-intensity tier along the latent continuum (theta).",
    "Each item must be a single concise first-person sentence reflecting ONE construct without double-barreled clauses.",
    "Output ONLY the item statements, one per line, with NO numbering, NO labels, and NO extra text."
  )

  tiers <- list(
    low_theta = "LOW THRESHOLD (theta around -1.5): Write mild, common everyday manifestations endorsed by roughly 80-85% of adults, avoiding extreme universal words such as 'always' or 'completely'.",
    mid_theta = "MODERATE THRESHOLD (theta around 0.0): Write typical, discriminating manifestations endorsed by roughly 50% of adults, separating above-average from below-average respondents.",
    high_theta = "HIGH THRESHOLD (theta around +1.5): Write strong, demanding, or uncommon manifestations endorsed by roughly 15-20% of adults, using clear commitment or intensity markers without absurdity."
  )

  attrs_str <- paste(attributes, collapse = ", ")
  avoid_block <- ""
  if (length(existing_items) > 0) {
    recent <- utils::tail(existing_items, 16)
    avoid_block <- paste0("\nDo NOT repeat or paraphrase these existing items:\n", paste(recent, collapse = "\n"))
  }

  out <- lapply(names(tiers), function(tn) {
    usr <- paste0(
      "Construct: ", construct_name, "\n",
      "Target attributes: ", attrs_str, "\n",
      "Target IRT Tier: ", tiers[[tn]], "\n",
      "Generate ", as.integer(items_per_tier),
      " unique, concise, single-sentence first-person Likert items strictly matching this intensity tier.",
      avoid_block
    )
    list(tier = tn, system_prompt = sys_prompt, user_prompt = usr)
  })
  stats::setNames(out, names(tiers))
}
