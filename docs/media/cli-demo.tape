# Record the CLI demo SVG: vhs docs/media/cli-demo.tape
Output docs/media/cli-demo.svg

Set Shell "bash"
Set Width 1100
Set Height 760
Set FontSize 16
Set FontFamily "JetBrains Mono"
Set Padding 20
Set Theme "Catppuccin Frappe"
Set TypingSpeed 40ms
Set Framerate 30
Set CursorBlink false
Set WindowBar Colorful

Hide
Type 'export PATH="$PWD/target/release:$PATH"'
Enter
Type 'export PS1="$ "'
Enter
Type 'clear'
Enter
Sleep 300ms
Show

Type "cat examples/demo.mps"
Enter
Sleep 2s

Type "jkopt solve examples/demo.mps --relax --method simplex"
Enter
Sleep 2.5s

Type "jkopt solve examples/demo.mps --method milp"
Enter
Sleep 4s
