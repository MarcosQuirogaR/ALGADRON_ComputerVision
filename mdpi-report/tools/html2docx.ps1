# Open the HTML written by typ2html.py in Word, embed the figures, add
# continuous line numbers and save as .docx (and optionally a PDF preview).
# Usage: pwsh tools/html2docx.ps1 <in.html> <out.docx> [<preview.pdf>]
param(
    [Parameter(Mandatory)] [string] $Html,
    [Parameter(Mandatory)] [string] $Docx,
    [string] $Pdf,
    [switch] $NoLineNumbers
)
$ErrorActionPreference = 'Stop'
$Html = (Resolve-Path $Html).Path
$Docx = [IO.Path]::GetFullPath($Docx)
$word = New-Object -ComObject Word.Application
$word.Visible = $false
$word.DisplayAlerts = 0
try {
    $doc = $word.Documents.Open($Html, $false, $true)   # ConfirmConversions=false, ReadOnly=true
    # Embed linked pictures so the .docx is self-contained
    foreach ($s in @($doc.InlineShapes)) {
        if ($s.LinkFormat) {
            $s.LinkFormat.SavePictureWithDocument = $true
            $s.LinkFormat.BreakLink()
        }
    }
    $doc.Fields.Unlink() | Out-Null
    # A4, 2.5 cm margins, continuous line numbering (as for peer review)
    $ps = $doc.PageSetup
    $ps.PaperSize = 7          # wdPaperA4
    foreach ($m in 'TopMargin', 'BottomMargin', 'LeftMargin', 'RightMargin') { $ps.$m = 70.9 }
    $ps.LineNumbering.Active = -not $NoLineNumbers
    $ps.LineNumbering.RestartMode = 2   # wdRestartContinuous
    $ps.LineNumbering.CountBy = 1
    $doc.SaveAs2($Docx, 16)    # wdFormatDocumentDefault (.docx)
    if ($Pdf) { $doc.ExportAsFixedFormat([IO.Path]::GetFullPath($Pdf), 17) }   # wdExportFormatPDF
    "pages: $($doc.ComputeStatistics(2)); pictures: $($doc.InlineShapes.Count); tables: $($doc.Tables.Count)"
    $doc.Close(0)
}
finally {
    $word.Quit()
    [void][Runtime.InteropServices.Marshal]::ReleaseComObject($word)
}
