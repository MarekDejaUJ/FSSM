# ==============================================================================
# FSSM Package - Data Documentation
# ==============================================================================
# Documentation for datasets shipped with the package.
# ==============================================================================


#' TAM-Style E-Reader Adoption Data
#'
#' A dataset of 174 respondents measuring constructs from the Technology
#' Acceptance Model (TAM) applied to e-reader adoption. Used as the primary
#' integration test fixture for `fssm()` in the PLS-SEM route.
#'
#' @format A data frame with 174 rows and 20 variables:
#' \describe{
#'   \item{PU_01, PU_02, PU_03}{Perceived Usefulness items (1-5).}
#'   \item{CO_01, CO_02, CO_03}{Compatibility items (1-5).}
#'   \item{EOU_01, EOU_02, EOU_03}{Ease of Use items (1-5).}
#'   \item{EMV_01, EMV_02, EMV_03}{Emotional Value items (1-5).}
#'   \item{AD_01, AD_02, AD_03}{Adoption Intention items (1-5).}
#'   \item{USE_01}{Technology Use indicator.}
#'   \item{Gender}{Respondent gender (1/2).}
#'   \item{Age}{Respondent age in years.}
#'   \item{Education}{Highest education level (ordinal).}
#'   \item{Ebook_reader_ownership}{Whether the respondent owns an e-reader (1/2).}
#' }
#' @source Anonymised survey collected by the package authors for methodological
#'   validation of the FSSM framework.
"tam_data"


#' Simulated FSSM Data for Information Behaviour Constructs
#'
#' A synthetic dataset of 200 observations on five information-behaviour
#' constructs (Information Motivation, Information Culture, Information
#' Empowerment, Information Literacy, Information Behaviour) plus demographic
#' confounders. Used in package examples and as a Route A (raw data) fixture.
#'
#' @format A data frame with 200 rows and 22 variables:
#' \describe{
#'   \item{IM_1, IM_2, IM_3, IM_4}{Information Motivation items (1-9 scale).}
#'   \item{IC_1, IC_2, IC_3, IC_4}{Information Culture items (1-9 scale).}
#'   \item{IE_1, IE_2, IE_3, IE_4}{Information Empowerment items (1-9 scale).}
#'   \item{IL_1, IL_2, IL_3, IL_4}{Information Literacy items (1-9 scale).}
#'   \item{IB_1, IB_2, IB_3, IB_4}{Information Behaviour items (1-9 scale).}
#'   \item{Age_Group}{Age band: "Early", "Mid", or "Late".}
#'   \item{Discipline}{Disciplinary background: "HSS", "STEM", or "MED".}
#' }
#' @source Simulated for package examples and tests.
"fssm_sim_data"
