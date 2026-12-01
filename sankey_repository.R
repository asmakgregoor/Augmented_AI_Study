library(networkD3)
library(htmltools)

USE_FAKE_FILES = TRUE # Set to TRUE here because the production photos are only available in the tag file.

BLINDED = TRUE
SIMULATED = TRUE


if (SIMULATED) {
  source('simulated_datasets_repository.R')
  
} else {
  source('datasets_repository.R')
}

source('plot_functions_repository.R')
source('panel_functions_repository.R')

# get the fake data frame, it contains data from production and study assessments
dfs <- getDataSets(use_fake_files = USE_FAKE_FILES, blinded = BLINDED)
emc_df_all <- dfs$emc_df
tagged_df <- dfs$tagged_d  
prod_df <-  emc_df_all[emc_df_all$data_source == 'production',]

T1 <- 0.59 

T0 <- 0.21 
T2 <- 0.93 


prod_df_algo_low <- prod_df[prod_df$nn_output < T0,]
prod_df_algo_high <- prod_df[prod_df$nn_output > T2,]

prod_df_to_derms <- prod_df[prod_df$nn_output >= T0 & prod_df$nn_output <= T2,]
n_low <- nrow(prod_df_algo_low)
n_high <- nrow(prod_df_algo_high)
n_ai <- n_low + n_high


all_should_visits <- unlist(should_visit_for_all_panels_of_n_workers(prod_df_to_derms, 3))


n_panel_to_high <- sum(all_should_visits)/20
n_panel_to_low <- (length((all_should_visits)) - sum(all_should_visits))/20


n_all <- nrow(prod_df)
print(n_all)
print(n_low + n_high + n_panel_to_low + n_panel_to_high)

cat(sprintf("total need to visit %.1f%%", (n_high + n_panel_to_high)/nrow(prod_df)*100))
cat(sprintf("total no need to visit %.1f%%\n", (n_low + n_panel_to_low)/nrow(prod_df)*100))

cat(sprintf("perc by panel = %.1f%%\n", (n_panel_to_high + n_panel_to_low)/n_all*100))
combined_service_ratio_by_panel = (n_panel_to_high + n_panel_to_low)/n_all


links <- data.frame(
  source = c(0,0,1,1),
  target = c(2,3,2,3),
  value = c(n_low, n_high,n_panel_to_low,n_panel_to_high)
)


nodes <- data.frame(
  name = c(sprintf('CNN %.1f%% (N = %.0f)', n_ai/n_all*100, n_ai) , sprintf('CNN followed by panel %.1f%% (N = %.0f)',(n_panel_to_high + n_panel_to_low)/n_all*100, (n_panel_to_high + n_panel_to_low)),  
                   sprintf('no need to visit %.1f%% (N = %.0f)', (n_low + n_panel_to_low)/n_all*100, n_low + n_panel_to_low), sprintf('should visit %.1f%% (N = %.0f)', (n_high + n_panel_to_high)/n_all*100, n_high + n_panel_to_high))
)

p_combine <- sankeyNetwork(Links = links, Nodes = nodes, Source = "source",
                   Target = "target", Value = "value", NodeID = "name",
                   units = "%", fontSize = 20, nodeWidth = 30)



# now sankey for the simple case where we only have AI using T1 to 
n_only_algo_low <- nrow(prod_df[prod_df$nn_output < T1,])
n_only_algo_high <- nrow(prod_df[prod_df$nn_output >= T1,])


links <- data.frame(
  source = c(0,0),
  target = c(1,2),
  value = c( n_only_algo_low, n_only_algo_high)
)




nodes <- data.frame(
  name = c(sprintf('CNN %.1f%% (N = %.0f)', 100, n_all) , 
           sprintf('no need to visit %.1f%% (N = %.0f)', (n_only_algo_low)/n_all*100, n_only_algo_low), sprintf('should visit %.1f%% (N = %.0f)', (n_only_algo_high)/n_all*100, n_only_algo_high))
 
)

p_ai <- sankeyNetwork(Links = links, Nodes = nodes, Source = "source",
                   Target = "target", Value = "value", NodeID = "name",
                   units = "%", fontSize = 20, nodeWidth = 30)


# sankey for 1 derm panel
all_should_visits <- unlist(should_visit_for_all_panels_of_n_workers(prod_df, 1))
#all_outcomes <- test_outcomes_for_all_panels_of_n_workers(prod_df, tagged_df, 3)


n_panel_to_high <- sum(all_should_visits)/6
n_panel_to_low <- (length((all_should_visits)) - sum(all_should_visits))/6

cat(sprintf('Panel only, low, high total %f %f %f\n', n_panel_to_low, n_panel_to_high, n_panel_to_low+n_panel_to_high))

links <- data.frame(
  source = c(0,0),
  target = c(1,2),
  value = c( n_panel_to_low, n_panel_to_high)
)


nodes <- data.frame(
  name = c(sprintf('Panel 1 derm %.1f%% (N = %.0f)', 100, n_all) , 
           sprintf('no need to visit %.1f%% (N = %.0f)', (n_panel_to_low)/n_all*100, n_panel_to_low), sprintf('should visit %.1f%% (N = %.0f)', (n_panel_to_high)/n_all*100, n_panel_to_high))
)

p_1derm <- sankeyNetwork(Links = links, Nodes = nodes, Source = "source",
                          Target = "target", Value = "value", NodeID = "name",
                          units = "%", fontSize = 20, nodeWidth = 30)





# sankey for the simple case where we only have a panel of 3 derms

all_should_visits <- unlist(should_visit_for_all_panels_of_n_workers(prod_df, 3))
#all_outcomes <- test_outcomes_for_all_panels_of_n_workers(prod_df, tagged_df, 3)


n_panel_to_high <- sum(all_should_visits)/20
n_panel_to_low <- (length((all_should_visits)) - sum(all_should_visits))/20

cat(sprintf('Panel only, low, high total %f %f %f\n', n_panel_to_low, n_panel_to_high, n_panel_to_low+n_panel_to_high))

links <- data.frame(
  source = c(0,0),
  target = c(1,2),
  value = c( n_panel_to_low, n_panel_to_high)
)


nodes <- data.frame(
  name = c(sprintf('Panel 3 derms %.1f%% (N = %.0f)', 100, n_all) , 
           sprintf('no need to visit %.1f%% (N = %.0f)', (n_panel_to_low)/n_all*100, n_panel_to_low), sprintf('should visit %.1f%% (N = %.0f)', (n_panel_to_high)/n_all*100, n_panel_to_high))
)

p_3derms <- sankeyNetwork(Links = links, Nodes = nodes, Source = "source",
                   Target = "target", Value = "value", NodeID = "name",
                   units = "%", fontSize = 20, nodeWidth = 30)



title1 <- "Service with one reader per photo"
title2 <- "CNN only"
title3 <- "Service of three readers per photo"
title4 <- "Augmented CNN-reader service with 3 reader panel" 

html_page <- browsable(
  tagList(
    div(style = "display: grid; grid-template-columns: repeat(2, 1fr); grid-gap: 40px; font-size: 20px;",
        div(
          div(title1, style = "text-align: center; margin-bottom: 10px;"),
          div(p_1derm, style = "border: 0px solid;")
        ),
        div(
          div(title2, style = "text-align: center; margin-bottom: 10px;"),
          div(p_ai, style = "border: 0px solid;")
        ),
        div(
          div(title3, style = "text-align: center; margin-bottom: 10px;"),
          div(p_3derms, style = "border: 0px solid;")
        ),
        div(
          div(title4, style = "text-align: center; margin-bottom: 10px;"),
          div(p_combine, style = "border: 0px solid;")
        )
    )
  )
)

# Show the HTML page in the R viewer
html_page

# Optionally save the output to an HTML file
save_html(html_page, file = "sankey_grid.html")








