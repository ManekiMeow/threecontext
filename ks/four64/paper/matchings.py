"""Generate the three edge matchings used in the proof (ReportLab)."""
from reportlab.pdfgen.canvas import Canvas
from reportlab.lib.colors import HexColor

canvas = Canvas("matchings.pdf", pagesize=(492, 115))
ink = HexColor("#163448")
green = HexColor("#006F68")
red = HexColor("#AF4517")
quiet = HexColor("#557185")
canvas.setFillColor(HexColor("#F0F6F5"))
canvas.roundRect(0, 0, 492, 115, 6, fill=1, stroke=0)
# Clockwise from upper left.
masks = ["000", "011", "110", "101"]
points = [(-40, 73), (40, 73), (40, 21), (-40, 21)]
for k, edges in enumerate([[(0, 1), (2, 3)], [(0, 3), (1, 2)], [(0, 2), (1, 3)]]):
    x = 82+164*k
    if k:
        canvas.setLineWidth(.6)
        canvas.setStrokeColor(HexColor("#CADBD8"))
        canvas.line(x-82, 9, x-82, 105)
    canvas.setFillColor(ink)
    canvas.setFont("Helvetica-Bold", 9.5)
    canvas.drawCentredString(x, 96, "AGREE AT BIT "+str(k+1))
    for a, b in edges:
        u, v = points[a], points[b]
        col = red if k == 0 and a == 0 else green
        canvas.setLineWidth(2.1)
        canvas.setStrokeColor(col)
        canvas.line(x+u[0], u[1], x+v[0], v[1])
        w = .50 if k != 2 else .29
        mx, my = x+u[0]*(1-w)+v[0]*w, u[1]*(1-w)+v[1]*w
        canvas.setFillColor(col)
        canvas.circle(mx, my, 8, fill=1, stroke=0)
        canvas.setFillColorRGB(1,1,1)
        canvas.setFont("Helvetica-Bold", 10)
        canvas.drawCentredString(mx, my-3.4, "1" if col == red else "0")
    for p, label in zip(points, masks):
        canvas.setFillColorRGB(1,1,1)
        canvas.setStrokeColor(quiet)
        canvas.setLineWidth(.8)
        canvas.roundRect(x+p[0]-15, p[1]-9, 30, 18, 3, fill=1, stroke=1)
        canvas.setFont("Courier-Bold", 11.5)
        canvas.setFillColor(ink)
        canvas.drawCentredString(x+p[0], p[1]-3.4, label)
canvas.showPage()
canvas.save()
