// Gray out a download button while there is nothing to download. The server names the button
// and whether it is enabled.
Shiny.addCustomMessageHandler("set-enabled", function (msg) {
  $("#" + msg.id).toggleClass("disabled", !msg.enabled)
    .attr("aria-disabled", msg.enabled ? null : "true")
    .attr("tabindex", msg.enabled ? null : "-1");
});

// Gray out radio choices whose data is not available. The server names the input and
// the values to disable; the choice stays listed so the user can see it is coming.
Shiny.addCustomMessageHandler("disable-choices", function (msg) {
  var values = [].concat(msg.values);
  $('input[name="' + msg.input + '"]').each(function () {
    if (values.indexOf(this.value) < 0) return;
    $(this).prop("disabled", true);
    $(this).closest(".form-check, .radio").addClass("text-muted")
      .find("label").append(" <small>(" + msg.note + ")</small>");
  });
});
