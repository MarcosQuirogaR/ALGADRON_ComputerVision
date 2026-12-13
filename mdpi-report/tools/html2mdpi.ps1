# Build the manuscript .docx on the official MDPI Remote Sensing Word template.
# Input: the two token files written by typ2html.py (<stem>_mdpi_a.html: article type,
# title, authors; <stem>_mdpi_b.html: affiliations to references). Each paragraph
# starts with @@kind@@, which selects the MDPI style; table cells take the table style.
# The template's history block (editor, dates, copyright), header, footer, line
# numbering and final publisher's note are kept as they are.
# Usage: powershell -File tools/html2mdpi.ps1 -Html <stem>.html -Template <remotesensing-template.dot>
#        -Docx <out.docx> [-Pdf <preview.pdf>]
param(
    [Parameter(Mandatory)] [string] $Html,
    [Parameter(Mandatory)] [string] $Template,
    [Parameter(Mandatory)] [string] $Docx,
    [string] $Pdf
)
$ErrorActionPreference = 'Stop'
$Html = (Resolve-Path $Html).Path
$base = Join-Path (Split-Path $Html) ([IO.Path]::GetFileNameWithoutExtension($Html))
$PartA = "$($base)_mdpi_a.html"; $PartB = "$($base)_mdpi_b.html"
$Docx = [IO.Path]::GetFullPath($Docx)
# The journal ships an OOXML template with a .dot name; Word only opens it as .dotx
$Tpl = Join-Path $env:TEMP 'remotesensing-template.dotx'
Copy-Item (Resolve-Path $Template).Path $Tpl -Force
Unblock-File $Tpl                    # a downloaded template carries Mark-of-the-Web, which Word refuses here

$styles = @{
    article = 'MDPI_1.1_article_type'; title = 'MDPI_1.2_title'; authors = 'MDPI_1.3_authornames'
    aff = 'MDPI_1.6_affiliation'; abshead = 'MDPI_1.7_abstract'; abs = 'MDPI_1.7_abstract'
    kw = 'MDPI_1.8_keywords'; line = 'MDPI_1.9_line'
    h1 = 'MDPI_2.1_heading1'; h2 = 'MDPI_2.2_heading2'; h3 = 'MDPI_2.3_heading3'
    p = 'MDPI_3.1_text'; pni = 'MDPI_3.2_text_no_indent'
    ol = 'MDPI_3.7_itemize'; ol1 = 'MDPI_3.7_itemize'; ul = 'MDPI_3.8_bullet'
    tcap = 'MDPI_4.1_table_caption'; fcap = 'MDPI_5.1_figure_caption'; fig = 'MDPI_5.2_figure'
    back = 'MDPI_6.2_back_matter'; ref = 'MDPI_8.1_references'
}

$word = New-Object -ComObject Word.Application
$word.Visible = $false
$word.DisplayAlerts = 0
try {
    $doc = $word.Documents.Add($Tpl)
    $n = $doc.Paragraphs.Count
        foreach ($cc in @($doc.ContentControls)) { $cc.LockContentControl = $false; $cc.LockContents = $false }
    # Paragraphs 4-10 are the framed history table (editor, dates, copyright): keep it
    $bodyStart = $doc.Paragraphs.Item(11).Range.Start
    foreach ($tb in @($doc.Tables)) { if ($tb.Range.Start -ge $bodyStart) { $tb.Delete() } }
    $n = $doc.Paragraphs.Count
    $doc.Range($doc.Paragraphs.Item(11).Range.Start, $doc.Paragraphs.Item($n - 1).Range.End).Delete() | Out-Null
    # Type, title and authors go into the template's own first three paragraphs
    $front = Get-Content "$($base)_mdpi_front.json" -Raw -Encoding UTF8 | ConvertFrom-Json
    function Get-Inner($i) { $r = $doc.Paragraphs.Item($i).Range; [void]$r.MoveEnd(1, -1); $r }   # without the paragraph mark
    (Get-Inner 1).Text = 'Article'
    (Get-Inner 2).Text = $front.title
    (Get-Inner 3).Text = ''
    $pos = $doc.Paragraphs.Item(3).Range.Start
    foreach ($a in $front.authors) {
        $name = $a[0]; $mark = $a[1]
        $rr = $doc.Range($pos, $pos); $rr.InsertAfter($name); $rr.Font.Superscript = 0; $pos += $name.Length
        $rr = $doc.Range($pos, $pos); $rr.InsertAfter($mark); $rr.Font.Superscript = -1; $pos += $mark.Length
    }
    $last = $doc.Paragraphs.Last.Range
    $doc.Range($last.Start, $last.Start).InsertFile($PartB)

    $ps = $doc.PageSetup
    $TextL = $doc.Styles.Item('MDPI_3.1_text').ParagraphFormat.LeftIndent
    $FullW = $ps.PageWidth - $ps.LeftMargin - $ps.RightMargin
    $TW = $FullW - $TextL

    # Styles from the tokens; paragraphs without a token are leftovers of the HTML import
    $restart = @()
    $paras = @($doc.Paragraphs)
    for ($i = $paras.Count - 1; $i -ge 0; $i--) {
        $p = $paras[$i]
        $r = $p.Range
        if ($r.Information(12)) { continue }                     # inside a table
        $t = $r.Text
        if ($t -match '^@@(\w+)@@') {
            $k = $Matches[1]
            $p.Style = $styles[$k]
            $st = $doc.Styles.Item($styles[$k])
            $r.Font.Name = $st.Font.Name; $r.Font.Size = $st.Font.Size
            $tok = $doc.Range($r.Start, $r.Start + $Matches[0].Length); $tok.Delete() | Out-Null
            if ($k -like 'ol*') { $restart += , @($p, ($k -eq 'ol1')) }
            if ($k -eq 'fig') { $p.LeftIndent = $TextL; $p.KeepWithNext = -1 }
            if ($k -eq 'tcap') { $p.KeepWithNext = -1; $p.KeepTogether = -1 }
            if ($k -eq 'fcap') { $p.KeepTogether = -1 }
            if ($k -like 'h*') { $p.KeepWithNext = -1 }
        }
        elseif ($t -match '^\s*$' -and $r.InlineShapes.Count -eq 0 -and $p.Style.NameLocal -notlike 'MDPI*') {
            $r.Delete() | Out-Null
        }
    }
    # Each numbered list starts again at 1 (in document order, from that point forward)
    # (written as text: the template's list numbering cannot be restarted reliably through COM)
    $num = 0
    for ($j = $restart.Count - 1; $j -ge 0; $j--) {
        $pp = $restart[$j][0]
        if ($restart[$j][1]) { $num = 0 }
        $num++
        $pp.Range.ListFormat.RemoveNumbers()
        $pp.Range.InsertBefore("$num.`t")
        $lf = $doc.Styles.Item('MDPI_3.7_itemize').ParagraphFormat
        $pp.LeftIndent = $lf.LeftIndent; $pp.FirstLineIndent = $lf.FirstLineIndent
        $pp.TabStops.ClearAll(); [void]$pp.TabStops.Add($lf.LeftIndent)
    }
    # Tabs in the affiliations
    $f = $doc.Content.Find
    [void]$f.Execute('@@TAB@@', $false, $false, $false, $false, $false, $true, 1, $false, '^t', 2)

    # Affiliation markers are superscript, as in the template
    foreach ($p in @($doc.Paragraphs)) {
        if ($p.Style.NameLocal -eq 'MDPI_1.6_affiliation') {
            $r = $p.Range; $k = $r.Text.IndexOf("`t")
            if ($k -gt 0) { $doc.Range($r.Start, $r.Start + $k).Font.Superscript = -1 }
        }
    }
    # Tables: table-body style; text-column width, or full width when they have many columns
    foreach ($tb in @($doc.Tables)) {
        if ($tb.Range.Text -like '*Academic Editor*') { continue }   # template history block
        $tb.Range.Style = 'MDPI_4.2_table_body'
        $tb.Range.Font.Name = 'Palatino Linotype'; $tb.Range.Font.Size = 9
        $tb.Rows.AllowBreakAcrossPages = 0
        $wide = $tb.Columns.Count -ge 6
        $tb.Rows.LeftIndent = [single]$(if ($wide) { 0 } else { $TextL })
        $tb.AllowAutoFit = -1; $tb.AutoFitBehavior(1)
        $tb.PreferredWidthType = 3; $tb.PreferredWidth = [single]$(if ($wide) { $FullW } else { $TW })
        if (-not $wide) { $tb.AutoFitBehavior(2) }                # wide tables keep content widths, no wrapping
        foreach ($row in @($tb.Rows)) { $row.Range.ParagraphFormat.KeepWithNext = -1 }
    }
    # Figures: text-column width, at most 60% of the page height, same factor in both directions
    foreach ($s in @($doc.InlineShapes)) {
        if ($s.Range.Information(12)) { continue }
        $w0 = $s.Width / ($s.ScaleWidth / 100); $h0 = $s.Height / ($s.ScaleHeight / 100)
        $pct = [Math]::Min($TW / $w0, 0.6 * $ps.PageHeight / $h0) * 100
        $s.ScaleWidth = $pct; $s.ScaleHeight = $pct
        $s.Range.ParagraphFormat.LineSpacingRule = 0
    }
    $doc.SaveAs2($Docx, 16)
    if ($Pdf) { $doc.ExportAsFixedFormat([IO.Path]::GetFullPath($Pdf), 17) }
    "pages: $($doc.ComputeStatistics(2)); pictures: $($doc.InlineShapes.Count); tables: $($doc.Tables.Count)"
    $doc.Close(0)
}
finally {
    try { $word.Quit() } catch {}
    [void][Runtime.InteropServices.Marshal]::ReleaseComObject($word)
}
