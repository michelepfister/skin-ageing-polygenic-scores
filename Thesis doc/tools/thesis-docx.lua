-- Prepare chapter Markdown for the thesis Word file.
-- 1. Drop review material: block quotes that say "delete", and every
--    "Notes for ..." section up to the next level-1 or level-2 heading.
-- 2. Strip heading numbers ("5.1. "), because the Word heading styles
--    of Master_Thesis_V3.docx number headings automatically.
-- 3. Set figures to 15 cm wide, so figure and caption fit on one page.
function Image(img)
  img.attributes.width = "15cm"
  return img
end

function Pandoc(doc)
  local out, skipping = {}, false
  for _, b in ipairs(doc.blocks) do
    if b.t == "Header" and b.level <= 2 then skipping = false end
    if b.t == "Header" and pandoc.utils.stringify(b):match("^Notes for") then skipping = true end
    local drop = skipping or (b.t == "BlockQuote" and pandoc.utils.stringify(b):lower():match("delete"))
    if not drop then
      if b.t == "Header" then
        local first = b.content[1]
        if first and first.t == "Str" and first.text:match("^%d+[%.%d]*$") then
          b.content:remove(1)
          if b.content[1] and b.content[1].t == "Space" then b.content:remove(1) end
        end
      end
      table.insert(out, b)
    end
  end
  doc.blocks = out
  return doc
end
