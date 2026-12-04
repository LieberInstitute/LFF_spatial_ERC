library("rsconnect")
library("here")
options(repos = BiocManager::repositories())
rsconnect::deployApp(
    appDir = here("code", "06_iSEE_app"),
    appFiles = c("app.R", "sce_ERC_iSEE.qs2","sn_colors.qs2"),
    appName = "LFF_ERC_snRNA-seq",
    account = "libd",
    server = "shinyapps.io"
)
