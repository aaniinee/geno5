import toytree
import toyplot.pdf

tre = toytree.tree("tree_MP.nwk")
canvas, axes, mark = tre.draw(width=800, height=2400) 
canvas.text(
    20,                   
    30,
    "Drzewo MP",
    style={"text-anchor": "start", "font-size": "20px"}
)
toyplot.pdf.render(canvas, "drzewo_MP.pdf")


tre = toytree.tree("tree_NJ.nwk")
canvas, axes, mark = tre.draw(width=800, height=2400) 
canvas.text(
    20,                    
    30,
    "Drzewo NJ",
    style={"text-anchor": "start", "font-size": "20px"}
)
toyplot.pdf.render(canvas, "drzewo_NJ.pdf")


tre = toytree.tree("tree_ML.treefile")
canvas, axes, mark = tre.draw(width=800, height=2400) 
canvas.text(
    20,                    
    30,
    "Drzewo ML",
    style={"text-anchor": "start", "font-size": "20px"}
)
toyplot.pdf.render(canvas, "drzewo_ML.pdf")