# Windows PowerShell 5.1 local OCR. Accepts only base64 PNG bytes through standard input.
$ErrorActionPreference='Stop'
[void][Windows.Media.Ocr.OcrEngine,Windows.Media.Ocr,ContentType=WindowsRuntime]
[void][Windows.Graphics.Imaging.BitmapDecoder,Windows.Graphics.Imaging,ContentType=WindowsRuntime]
[void][Windows.Storage.Streams.InMemoryRandomAccessStream,Windows.Storage.Streams,ContentType=WindowsRuntime]
[void][Windows.Globalization.Language,Windows.Globalization,ContentType=WindowsRuntime]
Add-Type -AssemblyName System.Runtime.WindowsRuntime
$bridge=[System.WindowsRuntimeSystemExtensions].GetMethods()|Where-Object{$_.Name -eq 'AsTask' -and $_.IsGenericMethod -and $_.GetGenericArguments().Count -eq 1 -and $_.GetParameters().Count -eq 1 -and $_.GetParameters()[0].ParameterType.Name -eq 'IAsyncOperation'+[char]96+'1'}|Select-Object -First 1
function Wait-OpticalRecognition($op,[Type]$res) {
 $t=$bridge.MakeGenericMethod($res).Invoke($null,@($op))
 [void]$t.Wait()
 return $t.Result
}
$engine=[Windows.Media.Ocr.OcrEngine]::TryCreateFromLanguage([Windows.Globalization.Language]::new('en-US'))
if($null -eq $engine){throw 'No local English OCR engine installed'}
[Console]::OutputEncoding=[System.Text.UTF8Encoding]::new($false)
while($true) {
 $line=[Console]::ReadLine()
 if([string]::IsNullOrEmpty($line)){break}
 try {
  $mem=[Windows.Storage.Streams.InMemoryRandomAccessStream]::new()
  $buffer=[System.IO.WindowsRuntimeStreamExtensions]::AsStreamForWrite($mem)
  $png=[Convert]::FromBase64String($line)
  $buffer.Write($png,0,$png.Length)
  $buffer.Flush()
  $mem.Seek(0)
  $decoder=Wait-OpticalRecognition ([Windows.Graphics.Imaging.BitmapDecoder]::CreateAsync($mem)) ([Windows.Graphics.Imaging.BitmapDecoder])
  $bitmap=Wait-OpticalRecognition ($decoder.GetSoftwareBitmapAsync()) ([Windows.Graphics.Imaging.SoftwareBitmap])
  $r=Wait-OpticalRecognition ($engine.RecognizeAsync($bitmap)) ([Windows.Media.Ocr.OcrResult])
  $tx=($r.Lines|ForEach-Object{$_.Text}) -join [char]10
  [Console]::WriteLine([Convert]::ToBase64String([System.Text.Encoding]::UTF8.GetBytes($tx)))
  $bitmap.Dispose()
  $buffer.Dispose()
 } catch {
  [Console]::WriteLine('ERR '+$_.Exception.Message)
 }
}
