########################################################
#R code accompanying "Global Predictability
#of Dengue from the El Niño–Southern Oscillation:
#Historical Validation and Prospective 2026-27 Outlook"
########################################################

#Create publication figures
library(rnaturalearth)
library(sf)

# =============================================================================
# FIGURE 1
# =============================================================================
add_region <- function(d){
  d %>% mutate(continent=countrycode(adm_0_name, "country.name", "continent"),
               region=case_when(
                 adm_0_name %in% c("MEXICO", "UNITED STATES OF AMERICA") ~ "North America",
                 adm_0_name %in% c("BELIZE","COSTA RICA","EL SALVADOR","GUATEMALA","HONDURAS","NICARAGUA","PANAMA", "GRENADA",
                                   "BARBADOS","CUBA","DOMINICAN REPUBLIC","HAITI","JAMAICA","PUERTO RICO","TRINIDAD AND TOBAGO") ~ "Central America & Caribbean",
                 continent=="Americas" ~ "South America",
                 continent=="Asia" ~ "Asia",
                 continent=="Oceania" ~ "Oceania",
                 TRUE ~ continent))
}

subnational_results <- add_region(subnational_results)
country_crps_summary <- add_region(country_crps_summary)
# Add continent to both result objects
subnational_results <- subnational_results %>%
  mutate(continent = countrycode(adm_0_name,
                                 origin = "country.name",
                                 destination = "continent"))

country_crps_summary <- country_crps_summary %>%
  mutate(continent = countrycode(adm_0_name,
                                 origin = "country.name",
                                 destination = "continent"))

# Check country names that don't match
subnational_results %>%
  filter(is.na(continent)) %>%
  distinct(adm_0_name)

country_crps_summary %>%
  filter(is.na(continent)) %>%
  distinct(adm_0_name)

skill_plot_data <- subnational_results %>%
  filter(is.finite(crps_skill), !is.na(adm_0_name))

country_order <- country_crps_summary %>%
  arrange(median_crps_skill) %>%
  pull(adm_0_name)

skill_plot_data <- skill_plot_data %>%
  mutate(adm_0_name = factor(adm_0_name, levels = country_order))

country_crps_plot <- country_crps_summary %>%
  mutate(adm_0_name = factor(adm_0_name, levels = country_order))

# Use same continent order in both panels
region_levels <- c("North America","Central America & Caribbean","South America","Asia","Oceania")

skill_plot_data <- subnational_results %>%
  filter(is.finite(crps_skill), !is.na(adm_0_name)) %>%
  mutate(adm_0_name=factor(adm_0_name, levels=country_order),
         region=factor(region, levels=region_levels))

country_crps_plot <- country_crps_summary %>%
  mutate(adm_0_name=factor(adm_0_name, levels=country_order),
         region=factor(region, levels=region_levels))


region_cols <- c(
  "North America"="#2166AC",
  "Central America & Caribbean"="#E69500",
  "South America"="#1B9E77",
  "Asia"="#C05A93",
  "Oceania"="#756BB1"
)
# -------------------------------------------------------------------------
# A) Distribution of subnational CRPS skill + country median
# -------------------------------------------------------------------------

p_crps_skill <- ggplot() +
  geom_vline(xintercept = 0, linetype = 2, linewidth = 0.5) +
  
  geom_point(data=skill_plot_data, aes(crps_skill,adm_0_name,color=region),
             alpha=.5, size=1.7, position=position_jitter(height=.12,width=0))+
  
  geom_point(
    data = country_crps_plot,
    aes(median_crps_skill, adm_0_name, color=region),
    shape = 18,
    size = 4) +
  
  scale_color_manual(values = region_cols, name = "Region")+
  
  scale_x_continuous(
    labels = scales::percent_format(accuracy = 1)) +
  
  coord_cartesian(xlim = c(-0.2, 0.2)) +
  
  labs(x = "CRPSS\n(ENSO vs. baseline models)", y = NULL, title = "A)") +
  
  theme_minimal(base_size = 12) +
  
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    legend.position = "none"
  )

# -------------------------------------------------------------------------
# B) Geographic prevalence of positive ENSO skill
# -------------------------------------------------------------------------

p_crps_prevalence <- country_crps_summary %>%
  filter(n_locations >= 5) %>%
  mutate(
    n_positive = round(prop_positive * n_locations),
    count_label = paste0(n_positive, "/", n_locations),
    region=factor(region, levels=region_levels)
  ) %>%
  arrange(prop_positive) %>%
  mutate(adm_0_name = factor(adm_0_name, levels = adm_0_name)) %>%
  
  ggplot(aes(prop_positive, adm_0_name, fill=region))+  
  geom_col(width = 0.7) +
  
  geom_text(
    aes(label = count_label),
    hjust = -0.15,
    size = 3) +
  scale_fill_manual(values = region_cols,name = "Region")+
  scale_x_continuous(
    labels = scales::percent,
    limits = c(0, 1.08)) +
  
  labs(
    x = "Proportion subnational units\nwith positive CRPSS",
    y = NULL,
    title = "B)") +
  
  theme_minimal(base_size = 12) +
  
  theme(
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title = element_text(face = "bold"),
    legend.position = "none")

# -------------------------------------------------------------------------
# Combine with one shared legend
# -------------------------------------------------------------------------
# Extract one legend
region_legend <- cowplot::get_legend(
  p_crps_prevalence +
    theme(
      legend.position = "bottom",
      legend.justification = "center",
      legend.box.just = "center"))

# Remove legends from individual panels
p_crps_skill_noleg <- p_crps_skill + theme(legend.position = "none")
p_crps_prevalence_noleg <- p_crps_prevalence + theme(legend.position = "none")

# Main panels
top <- cowplot::plot_grid(
  p_crps_skill_noleg,
  p_crps_prevalence_noleg,
  nrow = 1,
  rel_widths = c(1.35, 1)
)

# Force legend to center 
legend_row <- cowplot::plot_grid(
  NULL,
  region_legend,
  NULL,
  nrow = 1,
  rel_widths = c(1.1, 1.2, 0.9))

# Final figure
p_crps_combined <- cowplot::plot_grid(
  top,
  legend_row,
  ncol = 1,
  rel_heights = c(1, 0.07))

p_crps_combined


# =============================================================================
# FIGURE 2
# =============================================================================
country_results %>%
  summarise(
    n_total=n(),
    n_positive_skill=sum(crps_skill>0, na.rm=TRUE),
    prop_positive_skill=mean(crps_skill>0, na.rm=TRUE)
  )

# Keep only countries where ENSO improves out-of-sample prediction
country_projection_plot <- country_projection %>%
  left_join(country_results %>% select(adm_0_name, crps_skill), by="adm_0_name") %>%
  filter(is.finite(crps_skill), crps_skill>0) %>%
  mutate(
    seasonal_category=case_when(
      is.na(prob_below_normal) ~ NA_character_,
      prob_below_normal>=prob_near_normal & prob_below_normal>=prob_above_normal ~ "Below normal",
      prob_near_normal>=prob_below_normal & prob_near_normal>=prob_above_normal ~ "Near normal",
      TRUE ~ "Above normal"
    ),
    seasonal_confidence=pmax(prob_below_normal, prob_near_normal, prob_above_normal, na.rm=TRUE),
    enso_category=case_when(
      is.na(prob_enso_decrease) ~ NA_character_,
      prob_enso_decrease>=prob_enso_neutral & prob_enso_decrease>=prob_enso_increase ~ "ENSO decrease",
      prob_enso_neutral>=prob_enso_decrease & prob_enso_neutral>=prob_enso_increase ~ "Near-neutral ENSO effect",
      TRUE ~ "ENSO increase"
    ),
    enso_confidence=pmax(prob_enso_decrease, prob_enso_neutral, prob_enso_increase, na.rm=TRUE),
    month_label=factor(format(date,"%b %Y"), levels=format(projection_dates,"%b %Y"))
  )

# Order countries by LOYO predictive skill
country_heatmap_order <- country_projection_plot %>%
  distinct(adm_0_name, crps_skill) %>%
  arrange(crps_skill) %>%
  pull(adm_0_name)

country_projection_plot <- country_projection_plot %>%
  mutate(adm_0_name=factor(adm_0_name, levels=country_heatmap_order))


# A) ENSO-informed outlook relative to expected dengue
p_seasonal_outlook <- country_projection_plot %>%
  filter(adm_0_name != "VIET NAM")%>%
  mutate(
    prob_label=scales::percent(seasonal_confidence, accuracy=1),
    signed_confidence=case_when(
      seasonal_category=="Below normal" ~ -seasonal_confidence,
      seasonal_category=="Above normal" ~ seasonal_confidence,
      seasonal_category=="Near normal" ~ 0,
      TRUE ~ NA_real_
    )
  ) %>%
  ggplot(aes(month_label, fct_rev(adm_0_name), fill=signed_confidence)) +
  geom_tile(color="white", linewidth=.3) +
  geom_text(aes(label=prob_label, color=seasonal_category=="Near normal"), size=2.8) +
  scale_fill_gradient2(
    low="#2166AC", mid="grey88", high="#B2182B", midpoint=0, limits=c(-1,1),
    breaks=c(-1,-0.5, 0,0.5,1),
    labels=c("Below normal\n100%", "Below normal\n50%", "Near\nnormal", "Above normal\n50%", "Above normal\n100%"),
    name="Most likely category and probability", na.value="white",
    guide=guide_colorbar(barwidth=grid::unit(10,"cm"), barheight=grid::unit(.45,"cm"),
                         title.position="top", label.position="bottom")
  ) +
  scale_color_manual(values=c(`TRUE`="black",`FALSE`="white"), guide="none") +
  labs(x=NULL, y=NULL, title="Probabilistic ENSO-informed dengue outlook") + #
  theme_minimal(base_size=11) +
  theme(panel.grid=element_blank(), axis.text.x=element_text(angle=45,hjust=1),
        plot.title=element_text(face="bold"), legend.position="top")
p_seasonal_outlook

ggsave(
  "Figure2.tif",
  p_seasonal_outlook,
  width = 8,
  height = 6,
  dpi = 300,
  limitsize = FALSE
)

# =============================================================================
# FIGURE 3 (SUBNATIONAL PLOTS)
# =============================================================================

#create shapes: 
prep_country_shape <- function(shape_sf, country_name) {
  d <- shape_sf %>%
    filter(clean_join_name(adm_0_name) == clean_join_name(country_name)) %>%
    mutate(
      adm_0_join = clean_join_name(adm_0_name),
      adm_1_join = clean_join_name(adm_1_name)
    )
  
  if (nrow(d) == 0) stop("No Admin1 shapes found for ", country_name)
  d
}

#make sure names from shapefiles match opendengue 
clean_join_name <- function(x){
  x %>%
    as.character() %>%
    stringi::stri_trans_general("Latin-ASCII") %>%
    stringr::str_to_upper() %>%
    stringr::str_replace_all("[^A-Z0-9]"," ") %>%
    stringr::str_squish()
}

#function to create maps and order by month
make_country_projection_map <- function(country_name, projection_data, skill_data, shape_sf, projection_dates){
  
  month_levels <- format(projection_dates,"%b %Y")
  top_months <- month_levels[1:4]
  bottom_months <- month_levels[5:length(month_levels)]
  
  border_col <- "white"
  missing_fill <- "grey90"
  near_normal_fill <- "#fff7bc"
  palette_cols <- c("#08519c","#4292c6","#dbe9f6",near_normal_fill,"#fddbc7","#d6604d","#b2182b")
  palette_vals <- scales::rescale(c(-1,-.8,-.6,0,.6,.8,1))
  
  country_proj <- projection_data %>%
    filter(adm_0_name==country_name) %>%
    mutate(facet_date=format(date,"%b %Y"))
  
  country_shape <- prep_country_shape(shape_sf,country_name)
  
  shape_months <- map_dfr(projection_dates,function(d) country_shape %>% mutate(date=d)) %>%
    mutate(facet_date=format(date,"%b %Y"))
  
  skill_country <- skill_data %>%
    filter(adm_0_name==country_name) %>%
    mutate(adm_0_join=clean_join_name(adm_0_name),
           adm_1_join=clean_join_name(location_name),
           no_enso_skill=is.finite(crps_skill) & crps_skill<=0) %>%
    select(adm_0_join,adm_1_join,crps_skill,no_enso_skill)
  
  projection_map <- shape_months %>%
    left_join(skill_country,by=c("adm_0_join","adm_1_join")) %>%
    left_join(country_proj %>%
                select(adm_0_join,adm_1_join,date,seasonal_category,seasonal_confidence),
              by=c("adm_0_join","adm_1_join","date")) %>%
    mutate(facet_date=factor(facet_date,levels=month_levels),
           signed_probability=case_when(
             seasonal_category=="Below normal" ~ -seasonal_confidence,
             seasonal_category=="Near normal" ~ 0,
             seasonal_category=="Above normal" ~ seasonal_confidence,
             TRUE ~ NA_real_
           ))
  
  n_matched <- projection_map %>% st_drop_geometry() %>% filter(!is.na(seasonal_category)) %>% nrow()
  if(n_matched==0) stop("No Admin1 projection names matched Natural Earth shapes for ",country_name)
  
  fill_scale <- scale_fill_gradientn(
    colours=palette_cols, values=palette_vals, limits=c(-1,1),
    breaks=c(-1,-.8,-.6,0,.6,.8,1),
    labels=c("100%","80%","60%","Near normal","60%","80%","100%"),
    na.value=missing_fill, name="Most likely direction and probability"
  )
  
  make_month_map <- function(month_name){
    projection_map %>%
      filter(as.character(facet_date)==month_name) %>%
      ggplot() +
      geom_sf(aes(fill=signed_probability),color=border_col,linewidth=.25) +
      ggpattern::geom_sf_pattern(
        data=\(x) filter(x,no_enso_skill),
        pattern="stripe", pattern_fill="grey65", pattern_colour="grey65",
        pattern_angle=45, pattern_spacing=.05, pattern_density=0.2, pattern_size=.2,
        fill=NA, color=border_col, linewidth=.25
      ) +
      coord_sf(expand=FALSE) +
      fill_scale +
      labs(title=month_name) +
      theme_void(base_size=15) +
      theme(plot.title=element_text(face="bold",size=12,hjust=.5),
            plot.margin=margin(0,0,0,0),
            legend.position="none")
  }
  
  month_plots <- setNames(map(month_levels,make_month_map),month_levels)
  
  top_row <- cowplot::plot_grid(
    NULL,
    month_plots[[top_months[1]]],
    month_plots[[top_months[2]]],
    month_plots[[top_months[3]]],
    month_plots[[top_months[4]]],
    NULL,
    nrow=1,
    rel_widths=c(.25,1,1,1,1,.25)
  )
  
  bottom_row <- cowplot::plot_grid(
    month_plots[[bottom_months[1]]],
    month_plots[[bottom_months[2]]],
    month_plots[[bottom_months[3]]],
    month_plots[[bottom_months[4]]],
    month_plots[[bottom_months[5]]],
    nrow=1,
    rel_widths=rep(1,5)
  )
  
  title_plot <- ggplot() +
    annotate("text",x=0,y=.5,label=str_to_title(country_name),
             hjust=0,vjust=.5,fontface="bold",size=6) +
    xlim(0,1) + ylim(0,1) +
    theme_void() +
    theme(plot.margin=margin(0,0,0,0))
  
  probability_legend_plot <- ggplot(tibble(x=seq(-1,1,length.out=300),y=1),aes(x=x,y=y,fill=x)) +
    geom_tile() +
    scale_fill_gradientn(
      colours=palette_cols, values=palette_vals, limits=c(-1,1),
      breaks=c(-1,-.8,-.6,0,.6,.8,1),
      labels=c("100%","80%","60%","Near normal","60%","80%","100%"),
      name="Below normal                                      Above normal"
    ) +
    guides(fill=guide_colorbar(
      title.position="top", title.hjust=.5,
      barwidth=unit(10,"cm"), barheight=unit(.45,"cm")
    )) +
    theme_void(base_size=12) +
    theme(legend.position="bottom",
          legend.title=element_text(size=11,hjust=.5),
          legend.text=element_text(size=10))
  
  probability_legend_grob <- cowplot::get_legend(probability_legend_plot)
  
  status_legend_plot <- ggplot() +
    ggpattern::geom_rect_pattern(
      data=tibble(xmin=.20,xmax=.25,ymin=.2,ymax=.75),
      aes(xmin=xmin,xmax=xmax,ymin=ymin,ymax=ymax),
      inherit.aes=FALSE,
      pattern="stripe", pattern_colour="grey65", pattern_fill=NA,
      pattern_angle=45, pattern_spacing=.2, pattern_density=.03,
      pattern_size=.5, fill="white", colour="grey75"
    ) +
    annotate("text",x=.27,y=.5,label="No added ENSO predictive value",hjust=0,size=3.5) +
    annotate("rect",xmin=.60,xmax=.65,ymin=.2,ymax=.75,fill=missing_fill,colour="grey75") +
    annotate("text",x=.67,y=.5,label="No data / not evaluated",hjust=0,size=3.5) +
    coord_cartesian(xlim=c(0,1),ylim=c(0,1),clip="off") +
    theme_void()
  
  combined_legend <- cowplot::plot_grid(
    probability_legend_grob,
    status_legend_plot,
    ncol=1,
    rel_heights=c(1,.9),
    align="v")
  
  maps_only <- cowplot::plot_grid(
    title_plot,
    top_row,
    bottom_row,
    ncol=1,
    rel_heights=c(.10,1,1),
    align="v")
  
  cowplot::plot_grid(maps_only,
    combined_legend,
    ncol=1,
    rel_heights=c(1,.30),
    align="v")
}

#rename to match: 
subnational_shapes <- ne_states(returnclass="sf") %>%
  transmute(adm_0_name=str_to_upper(admin), adm_1_name=name,
    iso_3166_2=iso_3166_2, geometry) %>%
  mutate(adm_0_join=clean_join_name(adm_0_name),
    adm_1_join=clean_join_name(adm_1_name))

subnational_results <- subnational_results %>%
  mutate(
    adm_0_join=clean_join_name(adm_0_name),
    adm_1_name_crosswalk=case_when(
      adm_0_name=="AUSTRALIA" & location_name=="ACT" ~ "Australian Capital Territory",
      adm_0_name=="AUSTRALIA" & location_name=="NSW" ~ "New South Wales",
      adm_0_name=="AUSTRALIA" & location_name=="NT"  ~ "Northern Territory",
      adm_0_name=="AUSTRALIA" & location_name=="QLD" ~ "Queensland",
      adm_0_name=="AUSTRALIA" & location_name=="SA"  ~ "South Australia",
      adm_0_name=="AUSTRALIA" & location_name=="TAS" ~ "Tasmania",
      adm_0_name=="AUSTRALIA" & location_name=="VIC" ~ "Victoria",
      adm_0_name=="AUSTRALIA" & location_name=="WA"  ~ "Western Australia",
      adm_0_name=="COLOMBIA" & location_name=="GUAJIRA" ~ "La Guajira",
      adm_0_name=="COLOMBIA" & location_name=="NORTE SANTANDER" ~ "Norte de Santander",
      adm_0_name=="COLOMBIA" & location_name=="SAN ANDRES" ~ "San Andrés y Providencia",
      adm_0_name=="COLOMBIA" & location_name=="VALLE" ~ "Valle del Cauca",
      adm_0_name=="THAILAND" & location_name=="BANGKOK" ~ "Bangkok Metropolis",
      adm_0_name=="THAILAND" & location_name=="BUNGKAN" ~ "Bueng Kan",
      adm_0_name=="THAILAND" & location_name=="BURIRAM" ~ "Buri Ram",
      adm_0_name=="THAILAND" & location_name=="CHAINAT" ~ "Chai Nat",
      adm_0_name=="THAILAND" & location_name=="CHONBURI" ~ "Chon Buri",
      adm_0_name=="THAILAND" & location_name=="KAMPAENG PHET" ~ "Kamphaeng Phet",
      adm_0_name=="THAILAND" & location_name=="LOPBURI" ~ "Lop Buri",
      adm_0_name=="THAILAND" & location_name=="NONG BUA LAMPHU" ~ "Nong Bua Lam Phu",
      adm_0_name=="THAILAND" & location_name=="PHRA NAKHON SI AYUDHYA" ~ "Phra Nakhon Si Ayutthaya",
      adm_0_name=="THAILAND" & location_name=="PRACHUAP KHILIKHAN" ~ "Prachuap Khiri Khan",
      adm_0_name=="THAILAND" & location_name=="SAMUT PRAKARN" ~ "Samut Prakan",
      adm_0_name=="THAILAND" & location_name=="SAMUT SONGKHAM" ~ "Samut Songkhram",
      adm_0_name=="THAILAND" & location_name=="SI SAKET" ~ "Si Sa Ket",
      adm_0_name=="THAILAND" & location_name=="SINGBURI" ~ "Sing Buri",
      adm_0_name=="THAILAND" & location_name=="SUPHANBURI" ~ "Suphan Buri",
      adm_0_name=="THAILAND" & location_name=="TRAD" ~ "Trat",
      adm_0_name=="INDONESIA" & location_name=="BABEL" ~ "Bangka-Belitung",
      adm_0_name=="INDONESIA" & location_name=="D.I YOGYA" ~ "Yogyakarta",
      adm_0_name=="INDONESIA" & location_name=="DKI JAKARTA" ~ "Jakarta Raya",
      adm_0_name=="INDONESIA" & location_name=="KALIMANTAN SELATA" ~ "Kalimantan Selatan",
      adm_0_name=="INDONESIA" & location_name=="SULAWESI SELATA" ~ "Sulawesi Selatan",
      adm_0_name=="INDONESIA" & location_name=="SUMATERA SELATA" ~ "Sumatera Selatan",
      adm_0_name=="NICARAGUA" & location_name=="BILWI" ~ "Atlántico Norte",
      adm_0_name=="NICARAGUA" & location_name=="REGION AUTONOMA DEL ATLANTICO SUR" ~ "Atlántico Sur",
      TRUE ~ location_name
    ),
    adm_1_join=clean_join_name(adm_1_name_crosswalk)
  )


countries_with_subnational <- subnational_projection %>%
  filter(S_res=="Admin1") %>%
  group_by(adm_0_name) %>%
  summarise(n_admin1=n_distinct(location_name),.groups="drop") %>%
  filter(n_admin1>1) %>%
  inner_join(
    subnational_shapes %>% st_drop_geometry() %>% distinct(adm_0_name),
    by="adm_0_name"
  ) %>%
  pull(adm_0_name) %>%
  sort()

country_maps <- set_names(
  map(
    countries_with_subnational,
    make_country_projection_map,
    projection_data = subnational_projection,
    skill_data = subnational_results,
    shape_sf = subnational_shapes,
    projection_dates = projection_dates
  ),
  countries_with_subnational
)

#visualize map:
thailand <- country_maps[["THAILAND"]]
nicaragua <- country_maps[["NICARAGUA"]]


# =============================================================================
# FIGURE 4 
# =============================================================================
country_case_projection <- country_projection_uncertainty %>%
  left_join(
    country_projection %>% select(adm_0_name, date, baseline_cases),
    by=c("adm_0_name","date")
  )

baseline_label <- paste0("Seasonal reference")

country_case_lines <- bind_rows(
  country_case_projection %>%
    transmute(adm_0_name, date, series="ENSO ensemble median", cases=projected_cases_median),
  country_case_projection %>%
    transmute(adm_0_name, date, series=baseline_label, cases=baseline_cases)
)
skillful_countries <- country_results %>%
  filter(crps_skill > 0) %>%
  filter(adm_0_name != "VIET NAM") %>% #excluding Vietnam because it CRPS skill is borderline and unstable between runs
  pull(adm_0_name)

country_case_projection_plot <- country_case_projection %>%
  filter(adm_0_name %in% skillful_countries)

p_country_case_projection <- ggplot() +
  geom_ribbon(data=country_case_projection_plot,
              aes(x=date, ymin=projected_cases_low, ymax=projected_cases_high),
              fill="#9ECAE1", alpha=.35) +
  geom_line(data=country_case_projection_plot,
            aes(x=date, y=projected_cases_median, color="ENSO-informed projection"),
            linewidth=.9) +
  geom_point(data=country_case_projection_plot,
             aes(x=date, y=projected_cases_median, color="ENSO-informed projection"),
             size=1.6) +
  geom_line(data=country_case_projection_plot,
            aes(x=date, y=baseline_cases, color=baseline_label),
            linewidth=.8, linetype="dashed") +
  scale_color_manual(
    values=setNames(c("#2171B5","#7A7A7A"), c("ENSO-informed projection",baseline_label)),
    breaks=c("ENSO-informed projection",baseline_label), name=NULL
  ) +
  facet_wrap(~adm_0_name, scales="free_y", ncol=4) +
  scale_x_date(date_breaks="2 months", date_labels="%b\n%Y") +
  scale_y_continuous(
    limits=c(0, NA),
    expand=expansion(mult=c(0, .05)),
    labels=scales::label_number(scale_cut=scales::cut_short_scale())
  ) +
  labs(x=NULL, y="Projected dengue cases",
       title="ENSO-Informed Dengue Projections") +
  theme_minimal(base_size=11) +
  theme(
    panel.grid.minor=element_blank(),
    panel.grid.major.x=element_blank(),
    strip.text=element_text(face="bold"),
    axis.text.x=element_text(size=8),
    axis.text.y=element_text(size=10),
    axis.title.y =element_text(size=12),
    legend.text = element_text(size = 12),
    legend.position="bottom",
    plot.title=element_text(hjust=.5),
    plot.subtitle=element_text(hjust=.5)
  )

p_country_case_projection

ggsave(
  "Figure4.tif",
  p_country_case_projection,
  width = 8,
  height = 6,
  dpi = 300,
  limitsize = FALSE
)