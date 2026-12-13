# Open the HTML written by typ2html.py in Word and lay it out like the Typst
# MDPI template (mdpi_template.typ): A4, text column 6.19 cm from the left edge
# with a first-page side bar (citation, dates, licence), journal masthead,
# running header "Remote Sens. 2026, 18, x FOR PEER REVIEW  n of N", footer
# with DOI and journal link, figures at column width, continuous line numbers.
# Saves a .docx in print layout (and optionally a PDF preview).
# Usage: powershell -File tools/html2docx.ps1 -Html <in.html> -Docx <out.docx> [-Pdf <preview.pdf>]
param(
    [Parameter(Mandatory)] [string] $Html,
    [Parameter(Mandatory)] [string] $Docx,
    [string] $Pdf,
    [switch] $NoLineNumbers
)
$ErrorActionPreference = 'Stop'
$Html = (Resolve-Path $Html).Path
$Docx = [IO.Path]::GetFullPath($Docx)
$Side = Join-Path (Split-Path $Html) ([IO.Path]::GetFileNameWithoutExtension($Html) + '_sidebar.html')
$Figs = (Resolve-Path (Join-Path $PSScriptRoot '..\figures')).Path
$Root = (Resolve-Path (Join-Path $PSScriptRoot '..')).Path

# Geometry of mdpi_template.typ, in points
$cm = 28.3465
$PW = 595.3; $PH = 841.9
$Rm = 1.6 * $cm                      # outer margins (x)
$Lm = $Rm + 120 + 10                 # text column: side bar 120 pt + gutter 10 pt
$TW = $PW - $Lm - $Rm                # text width (374.4 pt)
$Out = $Lm - $Rm                     # negative indent that reaches the outer margin
$Grey = 0x55 + 0x55 * 256 + 0x55 * 65536

function Set-FullWidth($para) {
    $para.LeftIndent = - $Out
    $para.FirstLineIndent = 0
    $para.TabStops.ClearAll()
    [void]$para.TabStops.Add($TW, 2)  # right tab at the right margin
}
function Set-Rule($para, [int] $which) {
    # which: -1 top, -3 bottom
    $b = $para.Borders.Item($which)
    $b.LineStyle = 1; $b.LineWidth = 4; $b.Color = 0
}
function Format-Venue($range, [int] $from) {
    # italic "Remote Sens." and bold year, starting at character offset $from
    $s = $range.Start + $from
    $r = $range.Duplicate; $r.SetRange($s, $s + 12); $r.Italic = -1
    $r = $range.Duplicate; $r.SetRange($s + 13, $s + 17); $r.Bold = -1
}

$word = New-Object -ComObject Word.Application
$word.Visible = $false
$word.DisplayAlerts = 0
try {
    $doc = $word.Documents.Open($Html, $false, $true)
    foreach ($s in @($doc.InlineShapes)) {
        if ($s.LinkFormat) {
            $s.LinkFormat.SavePictureWithDocument = $true
            $s.LinkFormat.BreakLink()
        }
    }
    $doc.Fields.Unlink() | Out-Null
    # Convert to a native .docx first: an HTML-based document refuses some header edits
    $doc.SaveAs2($Docx, 16)
    $doc.Close(0)
    $doc = $word.Documents.Open($Docx)
    try { $doc.SetCompatibilityMode(15) } catch {}
    $doc.ActiveWindow.View.Type = 3          # print layout (HTML opens in web layout)

    # Front matter in its own section without line numbers (numbering starts at the Introduction)
    foreach ($para in @($doc.Paragraphs)) {
        if ($para.Range.Text -like '1. Introduction*') {
            $r = $para.Range; $r.Collapse(1); $r.InsertBreak(3)   # continuous section break
            break
        }
    }
    # Page
    $ps = $doc.PageSetup
    $ps.PageWidth = $PW; $ps.PageHeight = $PH
    $ps.TopMargin = 1.9 * $cm; $ps.BottomMargin = 79.2
    $ps.LeftMargin = $Lm; $ps.RightMargin = $Rm
    $ps.HeaderDistance = 22; $ps.FooterDistance = 30
    $ps.DifferentFirstPageHeaderFooter = -1
    $ps.LineNumbering.Active = -not $NoLineNumbers
    $ps.LineNumbering.RestartMode = 2
    $ps.LineNumbering.CountBy = 1
    $ps.LineNumbering.DistanceFromText = 6
    $doc.Sections.Item(1).PageSetup.LineNumbering.Active = 0
    $doc.Sections.Item(2).PageSetup.DifferentFirstPageHeaderFooter = -1

    # Figures at column width; their paragraphs need automatic line height
    foreach ($s in @($doc.InlineShapes)) {
        # scale by the same factor in both directions: column width, at most 60% of the page height
        $w0 = $s.Width / ($s.ScaleWidth / 100); $h0 = $s.Height / ($s.ScaleHeight / 100)
        $pct = [Math]::Min($TW / $w0, 0.6 * $PH / $h0) * 100
        $s.ScaleWidth = $pct; $s.ScaleHeight = $pct
        $s.Range.ParagraphFormat.LineSpacingRule = 0
        $cap = $s.Range.Paragraphs.Item(1).Next(1)
        if ($cap) { $cap.KeepTogether = -1 }
        $s.Range.ParagraphFormat.LeftIndent = 0
        $s.Range.ParagraphFormat.RightIndent = 0
    }
    # Tables at column width
    foreach ($t in @($doc.Tables)) { $t.Rows.LeftIndent = 0; $t.AllowAutoFit = -1; $t.AutoFitBehavior(1); $t.AutoFitBehavior(2) }

    # Article type, title and authors span the full width, as in the template
    for ($i = 1; $i -le 3; $i++) { $doc.Paragraphs.Item($i).LeftIndent = - $Out }
    # Front matter is not line-numbered (numbering starts at the Introduction)

    # Headings stay with the text that follows them
    foreach ($para in @($doc.Paragraphs)) { if ($para.OutlineLevel -lt 10) { $para.KeepWithNext = -1 } }
    # Keep figures with their captions and table captions with their tables
    foreach ($s in @($doc.InlineShapes)) { $s.Range.ParagraphFormat.KeepWithNext = -1 }
    foreach ($t in @($doc.Tables)) {
        $prev = $t.Range.Paragraphs.Item(1).Previous(1)
        if ($prev) { $prev.KeepWithNext = -1; $prev.KeepTogether = -1 }
        $t.Rows.AllowBreakAcrossPages = 0
        foreach ($row in @($t.Rows)) { $row.Range.ParagraphFormat.KeepWithNext = -1 }
    }

    $sec = $doc.Sections.Item(1)

    # First-page masthead: journal wordmark left, publisher mark right, rule below
    $h = $sec.Headers.Item(2)
    $h.Range.Text = "`t"
    $p = $h.Range.Paragraphs.Item(1)
    Set-FullWidth $p
    $p.SpaceAfter = 6
    Set-Rule $p -3
    $r = $h.Range; $r.Collapse(1)
    $pic = $r.InlineShapes.AddPicture((Join-Path $Figs "remotesensing-logo.png"), $false, $true)
    $pct = 1.05 * $cm / ($pic.Height / ($pic.ScaleHeight / 100)) * 100; $pic.ScaleHeight = $pct; $pic.ScaleWidth = $pct
    $r = $h.Range; $r.SetRange($r.End - 1, $r.End - 1)
    try {
        $pic = $r.InlineShapes.AddPicture((Join-Path $Root "mdpi.svg"), $false, $true)
        $pct = 1.2 * $cm / ($pic.Height / ($pic.ScaleHeight / 100)) * 100; $pic.ScaleHeight = $pct; $pic.ScaleWidth = $pct
    } catch { $r.InsertAfter('MDPI') }

    # Running header from page 2
    $h = $sec.Headers.Item(1)
    $txt = "Remote Sens. 2026, 18, x FOR PEER REVIEW`t"
    $h.Range.Text = $txt
    $p = $h.Range.Paragraphs.Item(1)
    Set-FullWidth $p
    Set-Rule $p -3
    $r = $h.Range; $r.SetRange($r.End - 1, $r.End - 1)
    [void]$doc.Fields.Add($r, 26)            # NUMPAGES
    $r = $h.Range; $r.SetRange($r.Start + $txt.Length, $r.Start + $txt.Length); $r.InsertAfter(' of ')
    $r = $h.Range; $r.SetRange($r.Start + $txt.Length, $r.Start + $txt.Length)
    [void]$doc.Fields.Add($r, 33)            # PAGE
    $h.Range.Font.Name = 'Palatino Linotype'; $h.Range.Font.Size = 8.5; $h.Range.Font.Color = $Grey
    Format-Venue $h.Range 0

    # Footer on every page
    foreach ($k in 1, 2) {
        $f = $sec.Footers.Item($k)
        $f.Range.Text = "Remote Sens. 2026, 5, December. https://doi.org/10.3390/rs-preprint`thttps://www.mdpi.com/journal/remotesensing"
        $p = $f.Range.Paragraphs.Item(1)
        Set-FullWidth $p
        Set-Rule $p -1
        $p.SpaceBefore = 0
        $f.Range.Font.Name = 'Palatino Linotype'; $f.Range.Font.Size = 8; $f.Range.Font.Color = 0
        Format-Venue $f.Range 0
    }

    # First-page side bar beside the abstract
    if (Test-Path $Side) {
        $anchor = $doc.Paragraphs.Item(1).Range
        $tb = $doc.Shapes.AddTextbox(1, $Rm, 380, 106, 330, $anchor)
        $tb.RelativeHorizontalPosition = 1; $tb.RelativeVerticalPosition = 1
        $tb.Left = $Rm; $tb.Top = 380
        $tb.Line.Visible = 0; $tb.Fill.Visible = 0
        $tb.WrapFormat.Type = 3
        $tf = $tb.TextFrame
        $tf.MarginLeft = 0; $tf.MarginRight = 0; $tf.MarginTop = 0; $tf.MarginBottom = 0
        $tf.TextRange.InsertFile($Side)
        $tf.TextRange.Font.Name = 'Palatino Linotype'; $tf.TextRange.Font.Size = 7
        $tf.TextRange.ParagraphFormat.Alignment = 0
        $tf.TextRange.ParagraphFormat.LineSpacingRule = 4; $tf.TextRange.ParagraphFormat.LineSpacing = 8.5
        $tf.TextRange.ParagraphFormat.SpaceAfter = 7; $tf.TextRange.ParagraphFormat.SpaceBefore = 0
        $tf.AutoSize = -1
    }

    $doc.Save()
    if ($Pdf) { $doc.ExportAsFixedFormat([IO.Path]::GetFullPath($Pdf), 17) }
    "pages: $($doc.ComputeStatistics(2)); pictures: $($doc.InlineShapes.Count); tables: $($doc.Tables.Count)"
    $doc.Close(0)
}
finally {
    try { $word.Quit(0) } catch {}
    [void][Runtime.InteropServices.Marshal]::ReleaseComObject($word)
}

