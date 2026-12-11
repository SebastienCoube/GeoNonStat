library(DiagrammeR)
library(rsvg)
library(DiagrammeRsvg)

# Message pour Seb (et moi). Pour tester en ligne : https://dreampuf.github.io/GraphvizOnline/?engine=dot

g1 <- grViz('
digraph workflow {

  graph [rankdir = TB, // TB = haut -> bas ; LR = gauche -> droite
    fontname = "Helvetica",
    nodesep = 0.4, // espace horizontal entre nœuds
    ranksep = 0.5, // espace vertical entre niveaux
    bgcolor = "white"]
    node [fontname = "Helvetica", fontsize = 11, shape = box, style = "rounded,filled", fillcolor = "#EAF2FB", color = "#3B6EA5", penwidth = 1.2]
    edge [fontname = "Helvetica", fontsize = 9,color = "#555555", arrowsize = 0.7]

    data [label = "Data\n(coordinates, observations,\ncovariates)", shape = cylinder, fillcolor = "#F5F5F5", color = "#888888"]
    
    splitData [label = <Train test split<BR/><FONT FACE="Courier">splitData()</FONT>>]


    datatrain[label = <Data on<BR/>train sites>, shape=cylinder, fillcolor = "#F5F5F5", color = "#888888"]
    datatestclose[label = <Data on<BR/>test "close" sites>, shape=cylinder, fillcolor = "#F5F5F5", color = "#888888"]
    datatestfar[label = <Data on<BR/>test "far" sites>, shape=cylinder, fillcolor = "#F5F5F5", color = "#888888"]

    vecchia[label = <Create a vecchia approximation<BR/><FONT FACE="Courier">createVecchia()</FONT>>]

    subgraph cluster_pp {
        label = "Optional Predictive processes (PP)"; fontcolor = "#2E7D4F"; fontsize=11
        style = "rounded,dashed"; color = "#2E7D4F";
        node [fillcolor = "#E6F4EA", color = "#2E7D4F"]
        PPnoise[label = <PP for noise<BR/><FONT FACE="Courier">createPP()</FONT>>]
        PPrange[label = <PP for range<BR/><FONT FACE="Courier">createPP()</FONT>>]
    }

    init [label = <Initialization<BR/><FONT FACE="Courier">GeoNonStat()</FONT>>]
    mcmc [label = <MCMC run<BR/><FONT FACE="Courier">GeoNonStatMcmc()</FONT><BR/>or <FONT FACE="Courier">automaticMcmc()</FONT>>]

    est [label = <Estimation<BR/><FONT FACE="Courier">estimate()<BR/>+plotEstimation()</FONT>>]

    pred [label = <Prediction<BR/><FONT FACE="Courier">predictGeoNonStat()<BR/>+plotPrediction()<BR/>+drawEllipses()</FONT>>]
    // LINKS
    data -> splitData
    splitData -> {datatrain, datatestclose, datatestfar}
    datatrain -> vecchia
    vecchia -> {PPnoise, PPrange, init}
    datatrain -> init
    PPnoise -> init
    PPrange -> init

    init -> mcmc
   mcmc:nw -> mcmc:sw [label = <additional iterations<BR/>after<FONT FACE="Courier"> mcmcDiags()<BR/></FONT>>] // boucle

    mcmc -> est
    mcmc -> pred
    datatestclose -> pred
    datatestfar -> pred

    // Forcer deux nœuds sur la même ligne
    { rank = same; datatrain; datatestclose; datatestfar }
    { rank = same; pred; est }
}
')

g1 

svg <- export_svg(g1)
writeLines(svg, "vignettes/schema_workflow_validation.svg")                       # SVG
rsvg::rsvg_png(charToRaw(svg), "vignettes/schema_workflow_validation.png", width = 2000)        
file.remove("vignettes/schema_workflow_validation.svg")




g2 <- grViz('
digraph workflow {

  graph [rankdir = TB, // TB = haut -> bas ; LR = gauche -> droite
    fontname = "Helvetica",
    nodesep = 0.4, // espace horizontal entre nœuds
    ranksep = 0.5, // espace vertical entre niveaux
    bgcolor = "white"]
    node [fontname = "Helvetica", fontsize = 11, shape = box, style = "rounded,filled", fillcolor = "#EAF2FB", color = "#3B6EA5", penwidth = 1.2]
    edge [fontname = "Helvetica", fontsize = 9,color = "#555555", arrowsize = 0.7]

    data [label = "Data\n(coordinates, response,\ncovariates)", shape = cylinder, fillcolor = "#F5F5F5", color = "#888888"]
    
    newdata[label = <Data on new coordinates<BR/>(coordinates, covariates)>, shape=cylinder, fillcolor = "#F5F5F5", color = "#888888"]

    vecchia[label = <Create a vecchia approximation<BR/><FONT FACE="Courier">createVecchia()</FONT>>]

    subgraph cluster_pp {
        label = "Optional Predictive processes (PP)"; fontcolor = "#2E7D4F"; fontsize=11
        style = "rounded,dashed"; color = "#2E7D4F";
        node [fillcolor = "#E6F4EA", color = "#2E7D4F"]
        PPnoise[label = <PP for noise<BR/><FONT FACE="Courier">createPP()</FONT>>]
        PPrange[label = <PP for range<BR/><FONT FACE="Courier">createPP()</FONT>>]
    }

    init [label = <Initialization<BR/><FONT FACE="Courier">GeoNonStat()</FONT>>]
    mcmc [label = <MCMC run<BR/><FONT FACE="Courier">GeoNonStatMcmc()</FONT><BR/>or <FONT FACE="Courier">automaticMcmc()</FONT>>]

    est [label = <Estimation<BR/><FONT FACE="Courier">estimate()<BR/>+plotEstimation()</FONT>>]

    pred [label = <Prediction<BR/><FONT FACE="Courier">predictGeoNonStat()<BR/>+plotPrediction()<BR/>+drawEllipses()</FONT>>]
    // LINKS
    data -> vecchia
    vecchia -> {PPnoise, PPrange, init}
    data -> init
    PPnoise -> init
    PPrange -> init

    init -> mcmc
   mcmc:nw -> mcmc:sw [label = <additional iterations<BR/>after<FONT FACE="Courier"> mcmcDiags()<BR/></FONT>>] // boucle

    mcmc -> est
    mcmc -> pred
    newdata -> pred

    // Forcer deux nœuds sur la même ligne
    { rank = same; pred; est }
}
')

g2

svg <- export_svg(g2)
writeLines(svg, "vignettes/schema_workflow_inference.svg")                       # SVG
rsvg::rsvg_png(charToRaw(svg), "vignettes/schema_workflow_inference.png", width = 2000)        
file.remove("vignettes/schema_workflow_inference.svg")
