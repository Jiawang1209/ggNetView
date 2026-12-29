-- The GitHub preview, GitHub itself and pkgdown all render the same R fences.
-- Keep the gutter outside the fence so copying code never inserts line numbers.
function CodeBlock(block)
  local _, breaks = block.text:gsub("\n", "")
  if block.text:match("^#>") then
    block.text = block.text:gsub("[ \t]+\n", "\n"):gsub("[ \t]+$", "")
    -- Session information already has its own collapsible section.
    if breaks >= 12 and not block.text:match("^#> R version") then
      return {
        pandoc.RawBlock("html", "<details><summary>Show R output</summary>"),
        block,
        pandoc.RawBlock("html", "</details>")
      }
    end
    return block
  end
  if not block.classes:includes("r") then return end

  local numbers = {}
  for i = 1, breaks + 1 do numbers[i] = i end

  -- HTML attributes keep both columns aligned if a viewer strips the styles.
  local gutter = '<table class="readme-code" role="presentation" ' ..
    'style="display:table;table-layout:fixed;width:100%"><tr style="border:0">' ..
    '<td valign="top" align="right" aria-hidden="true" ' ..
    'style="width:3em;padding:0;border:0;-webkit-user-select:none;user-select:none">' ..
    '<pre style="padding-inline:10px;color:#627387;border-radius:0;border-right:1px solid #dbe2ea">' ..
    table.concat(numbers, "&#10;") ..
    '</pre></td><td valign="top" style="padding:0;border:0">'

  return {
    pandoc.RawBlock("html", gutter),
    block,
    pandoc.RawBlock("html", "</td></tr></table>")
  }
end
